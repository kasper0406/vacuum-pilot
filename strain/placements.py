"""Sensitivity of the frequency-split check to amplitude, phase and noise placement.

All placements reuse the GW150914 record. Their spread is descriptive.
"""
import csv
from itertools import product

import jax
import jax.numpy as j
import numpy as np

from comparator import EVENTS, OUT, fit_binary, p, read_event, verify_inputs
from injections import CENTER, EPOCH, signal

TIMES = tuple(i+0.5 for i in (*range(4, 14), *range(19, 29)))
LEVELS = (0.5, 1., 2.)
PHASES = (0, 90, 180, 270)


def run():
    data, template = read_event("GW150914")
    noise = j.fft.rfft(data*p.edge)
    w = jax.vmap(p.spectrum)(data)
    low, high = w*(p.f < 100), w*(p.f >= 100)
    binary, peaks, _ = fit_binary(noise, template, w, EVENTS["GW150914"][2])
    relocated = j.fft.rfft(j.roll(j.fft.irfft(binary), CENTER-int(peaks[0]), axis=-1))

    def power(x):
        return float(j.sum(w*abs(x)**2))

    # Roll already tapered records so each nominal arrival is at EPOCH.
    # This leaves the template, the weights and the lag search unchanged.
    offsets = {t: j.fft.rfft(j.roll(data*p.edge, CENTER-round(t*p.fs), axis=-1))
               for t in TIMES}
    rows, summary = [], []
    for name, shape in (("binary", relocated), ("log_2.0_0.0", signal(p.burst(2., 0.), -28, -1.))):
        shape = shape*np.sqrt(power(binary)/power(shape))
        for level in LEVELS:
            gains = []
            for phase, t in product(PHASES, TIMES):
                # Rotate positive frequencies. DC and Nyquist have zero weight.
                x = offsets[t] + level*(1j**(phase//90))*shape
                pred, times, _ = fit_binary(x, template, low, EPOCH)
                gain = float(j.sum(high*(abs(x)**2-abs(x-pred)**2)))/(level**2*power(binary))
                gains.append(gain)
                rows.append(dict(signal=name, level=level, phase_deg=phase, t=t, gain=gain,
                                 H_offset_ms=1000*(times[0]-CENTER)/p.fs,
                                 L_offset_ms=1000*(times[1]-CENTER)/p.fs))
            q10, med, q90 = np.percentile(gains, (10, 50, 90))
            summary.append(dict(signal=name, level=level, count=len(gains), q10=q10,
                                median=med, q90=q90, positive=sum(g>0 for g in gains)))
            print(summary[-1], flush=True)
    for filename, records in (("placements.csv", rows), ("placement_summary.csv", summary)):
        with (OUT / filename).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=records[0])
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    verify_inputs(False)
    OUT.mkdir(exist_ok=True)
    run()
