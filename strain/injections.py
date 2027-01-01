"""Specificity of binary subtraction on finite software signals in one noise realization."""
import csv

import jax
import jax.numpy as j
import numpy as np

from comparator import OUT, fit_binary, p, read_event, rescan, verify_inputs

EPOCH = 22.5
CENTER = int(EPOCH*p.fs)


def signal(model, delay, relative):
    h = j.roll(model, CENTER)
    return j.fft.rfft(j.stack([h, relative*j.roll(h, delay)]))


def blip(freq, q, phase):
    # A sine-Gaussian in the circular time convention of the pilot templates.
    t = j.fft.fftfreq(p.n, p.fs/p.n)
    phase_time = 2*j.pi*freq*t
    return j.exp(-0.5*(phase_time/q)**2)*j.cos(phase_time + phase)


def controls():
    for a, b in p.bank:
        yield f"log_{a}_{b}", signal(p.burst(a, b), -28, -1.)
    for freq in (70, 150, 300):
        yield f"sg_{freq}_H", signal(blip(freq, 9, 0.), 0, 0.)
        yield f"sg_{freq}_pair", signal(blip(freq, 9, 0.), -28, -1.)


def run():
    data, template = read_event("GW150914")
    noise = j.fft.rfft(data*p.edge)
    weights = jax.vmap(p.spectrum)(data)
    binary, peaks, _ = fit_binary(noise, template, weights, 16.44)
    relocated = j.fft.rfft(j.roll(j.fft.irfft(binary), CENTER-int(peaks[0]), axis=-1))

    low = weights*(p.f < 100)
    high = weights*(p.f >= 100)

    def power(x, band=weights):
        return float(j.sum(band*abs(x)**2))

    # Scores are recomputed for the entire log bank, normalizing with unmodified
    # strain. Use the same binary fit for every signal, including the blips.
    window = slice(CENTER-p.fs//4, CENTER+p.fs//4)
    rows = []
    for name, sig in [("binary", relocated), *controls()]:
        sig = sig * np.sqrt(power(binary)/power(sig))
        pure, _, _ = fit_binary(sig, template, weights, EPOCH)
        removed = 1 - power(sig-pure)/power(sig)
        pure_low, _, _ = fit_binary(sig, template, low, EPOCH)
        # Normalize by full signal power even for the 70 Hz blip, whose
        # actual high-band content is negligible.
        high_fraction = power(sig, high)/power(sig)
        predicted = high_fraction - power(sig-pure_low, high)/power(sig)
        injected = noise + sig
        fitted, _, _ = fit_binary(injected, template, weights, EPOCH)
        scores = rescan(j.stack([noise, injected, injected-fitted]), weights)
        baseline, before, after = np.asarray(scores[:, window].max(1))
        predicted_model, _, _ = fit_binary(injected, template, low, EPOCH)
        high_scores = rescan(j.stack([noise, injected, injected-predicted_model]), high)
        base_hi, before_hi, after_hi = np.asarray(high_scores[:, window].max(1))
        gain = (power(injected, high)-power(injected-predicted_model, high))/power(sig)
        row = dict(signal=name, noiseless_power_removed=removed, baseline=baseline,
                   before=before, after=after, high_fraction=high_fraction,
                   noiseless_high_gain=predicted, injected_high_gain=gain,
                   baseline_hi=base_hi, before_hi=before_hi, after_hi=after_hi)
        print(name, f"{removed:.4f}  {before:.3f} -> {after:.3f}", flush=True)
        rows.append(row)
    return rows


if __name__ == "__main__":
    verify_inputs(False)
    OUT.mkdir(exist_ok=True)
    records = run()
    with (OUT / "injections.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
