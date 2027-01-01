"""Fixed binary waveforms as negative controls for the pilot log-chirp statistic."""
import argparse
import csv
import hashlib
from pathlib import Path
from urllib.request import urlopen

import h5py
import jax
import jax.numpy as j
import numpy as np

import pilot as p

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / ".inputs"
OUT = HERE.parent / "results"
COMMIT = "557a873b7306836faea1a321f1cd9d12745e9692"
URL = f"https://raw.githubusercontent.com/gwosc-tutorial/LOSC_Event_tutorial/{COMMIT}/"
# File versions and approximate peak seconds from BBH_events_v3.json.
EVENTS = {"GW150914": (1126259446, 2, 16.44),
          "GW151226": (1135136334, 2, 16.65),
          "GW170104": (1167559920, 1, 16.60)}
DIGESTS = {name: digest for digest, name in
           (s.split() for s in (HERE / "inputs.sha256").read_text().splitlines())}


def verify_inputs(download):
    CACHE.mkdir(exist_ok=True)
    for name, digest in DIGESTS.items():
        path = CACHE / name
        if not path.exists():
            if not download:
                raise FileNotFoundError(f"{path} missing. Use --download to retrieve public data.")
            with urlopen(URL + name, timeout=60) as response:
                raw = response.read()
            if hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError(f"Unexpected download for {name}")
            path.write_bytes(raw)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Invalid digest for {path}")


def read_event(event):
    gps, version, _ = EVENTS[event]
    records = []
    for d in ("H", "L"):
        with h5py.File(CACHE / f"{d}-{d}1_LOSC_4_V{version}-{gps}-32.hdf5") as h:
            strain = h["strain/Strain"]
            if strain.attrs["Xspacing"] != 1/p.fs or strain.attrs["Xstart"] != gps:
                raise ValueError("Detector timing mismatch")
            np.testing.assert_array_equal(h["quality/simple/DQmask"][:], np.full(32, 127))
            records.append(strain[:])
    with h5py.File(CACHE / f"{event}_4_template.hdf5") as h:
        template = h["template"][:].astype(float)
    records = np.stack(records)
    for x in (records, template):
        if x.shape != (2, p.n) or not np.isfinite(x).all():
            raise ValueError("Invalid input shape or values")
    return j.asarray(records)*1e21, j.asarray(template)/np.max(np.abs(template))


def fit_binary(data_fft, template, weights, epoch):
    """Weighted least squares over both real polarizations and discrete lags.

    The detector coefficients are free. Only the 40-sample lag cut couples the fits.
    DC and Nyquist have zero weight, so irfft correlations need a factor n/2.
    """
    peak = int(j.argmax(j.sum(template**2, axis=0)))
    basis = j.fft.rfft(template*p.edge)
    gram = j.einsum("if,df,jf->dij", j.conj(basis), weights, basis).real
    if not bool(j.all(j.linalg.eigvalsh(gram)[:, 0] > 0)):
        raise ValueError("Degenerate binary polarization basis")
    corr = j.fft.irfft((data_fft*weights)[:, None, :]*j.conj(basis))*(p.n/2)
    positions = j.arange(int(np.ceil((epoch-.05)*p.fs)), int((epoch+.05)*p.fs)+1)
    dots = corr[:, :, (positions - peak) % p.n]
    coeff = j.linalg.solve(gram, dots)
    gain = j.sum(coeff*dots, axis=1)
    pairs = gain[0, :, None] + gain[1, None, :]
    valid = abs(positions[:, None] - positions[None, :]) <= 40
    ij = j.array(j.unravel_index(j.argmax(j.where(valid, pairs, -j.inf)), pairs.shape))
    times = positions[ij]
    fits = coeff[j.arange(2), :, ij]
    model = jax.vmap(j.roll)(fits @ (template*p.edge), times - peak)
    return j.fft.rfft(model), np.asarray(times), np.asarray(fits)


@jax.jit
def rescan(series, weights):
    """Score multiple Fourier-domain series with the first series' normalization."""
    def one(ab):
        match = weights*j.conj(j.fft.rfft(p.burst(*ab)))
        z = abs(j.fft.ifft(series*match, n=p.n))
        scale = j.sqrt(j.sum(z[0]**2*p.off, axis=-1, keepdims=True)/(2*j.sum(p.off)))
        q = z/scale
        l = jax.lax.reduce_window(q[:, 1], -j.inf, jax.lax.max, (1, 81), (1, 1), "SAME")
        return j.minimum(q[:, 0], l)
    return jax.lax.map(one, j.asarray(p.bank)).max(axis=0)


def analyze(event):
    data, template = read_event(event)
    _, _, epoch = EVENTS[event]
    w = jax.vmap(p.spectrum)(data)
    observed = j.fft.rfft(data*p.edge)
    rows, traces = [], []
    for case, train, test in (("full", w, w), ("low_to_high", w*(p.f < 100), w*(p.f >= 100))):
        model, times, fits = fit_binary(observed, template, train, epoch)
        residual = observed - model
        before, after = np.asarray(rescan(j.stack([observed, residual]), test))
        if not (np.isfinite(before).all() and np.isfinite(after).all()):
            raise ValueError("Invalid score")
        k, l = times
        region = slice(16*p.fs, 17*p.fs)
        initial = region.start + before[region].argmax()
        final = region.start + after[region].argmax()
        # Positive only if the subtraction removes more weighted power than it adds.
        reduction = j.sum(test*(abs(observed)**2 - abs(residual)**2), axis=-1)
        power = j.sum(test*abs(model)**2, axis=-1)
        if case == "full":
            full_power = power.sum()
        rows.append(dict(event=event, case=case, H_peak_s=k/p.fs, L_peak_s=l/p.fs,
                         delay_ms=(l-k)*1000/p.fs, H_plus=fits[0, 0], H_cross=fits[0, 1],
                         L_plus=fits[1, 0], L_cross=fits[1, 1],
                         before=before[region].max(), after=after[region].max(),
                         before_s=initial/p.fs, after_s=final/p.fs,
                         after_at_original=after[initial],
                         before_off=before[p.off].max(), after_off=after[p.off].max(),
                         power_gain_over_model=float(reduction.sum()/power.sum()),
                         gain_over_full_fit=float(reduction.sum()/full_power)))
        for i, (x, y) in enumerate(zip(before.reshape(-1, 64).max(1), after.reshape(-1, 64).max(1))):
            if 2 <= i/64 < 30:
                traces.append((event, case, i/64, x, y))
        if event == "GW150914" and case == "full":
            pilot = np.loadtxt(HERE / "score_trace.csv", delimiter=",", skiprows=1)
            np.testing.assert_allclose(before.reshape(-1, 64).max(1)[128:1920],
                                       pilot[:, 1], atol=5.1e-7, rtol=0)
    return rows, traces


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="fetch missing, pinned LOSC files")
    verify_inputs(parser.parse_args().download)
    OUT.mkdir(exist_ok=True)
    results, traces = [], []
    for name in EVENTS:
        summary, trace = analyze(name)
        results.extend(summary)
        traces.extend(trace)
    with (OUT / "binary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)
    with (OUT / "binary_trace.csv").open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["event", "case", "start_s", "before", "after"])
        out.writerows(traces)
