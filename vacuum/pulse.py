"""Matrix Jacobi fields for a smooth finite Brinkmann wave, from a point."""
import csv
from functools import partial
from pathlib import Path

import jax
import jax.numpy as j
import numpy as np

from experiment import integrate  # also enables float64

OUT = Path(__file__).resolve().parents[1] / "results"
LENGTH = 8.0
SAFE = ((0.25, 3.75), (5.25, 7.75))
FREQUENCIES = (16, 32, 64, 128, 256, 512)
STEPS = (65536, 131072, 262144)


def envelope(u):
    # C-infinity step from 0 to 1 in one affine unit, then its reflection.
    z = j.clip(j.minimum(u, 7.0 - u), 1e-12, 1 - 1e-12)
    return jax.nn.sigmoid(1 / (1 - z) - 1 / z)


@partial(jax.jit, static_argnames=("n", "averaged"))
def beam(w, n, angle=0.37, rate=0.6, averaged=False):
    """Return D and D' for the two columns of the parallel screen frame."""
    def rhs(u, y):
        f = envelope(u)
        if averaged:
            acceleration = -0.5 * f**2 * y[0]
        else:
            phi = 2 * (angle + rate * u)
            c, s = j.cos(phi), j.sin(phi)
            tidal = w * f * j.cos(w * u) * j.array([[c, s], [s, -c]])
            acceleration = tidal @ y[0]
        return j.stack([y[1], acceleration])

    return integrate(rhs, j.stack([j.zeros((2, 2)), j.eye(2)]), LENGTH, n)


def transpose(a):
    return a.swapaxes(-1, -2)


def crossing(u, y):
    i, = np.flatnonzero((y[:-1] <= 0) & (y[1:] > 0))
    return u[i] - y[i] * (u[i+1] - u[i]) / (y[i+1] - y[i])


def foci(u, d, v, center):
    # D D'^{-1} stays regular here. Its two eigenvalues count even a double
    # zero that det(D) alone could miss. Check the chart on every mesh.
    near = abs(u - center) < 0.25
    if np.min(np.linalg.svd(v[near], compute_uv=False)) < 0.25:
        raise ValueError("Singular velocity chart")
    r = d[near] @ np.linalg.inv(v[near])
    np.testing.assert_allclose(r, transpose(r), atol=1e-7)
    values = np.linalg.eigvalsh((r + transpose(r))/2)
    return sorted(crossing(u[near], x) for x in values.T)


def integral(x, step):
    return np.r_[0., np.cumsum((x[1:] + x[:-1]) * (step/2))]


def shear_tests(u, d, v, w):
    step = u[1]
    stats = {}
    local_error = 0.
    # h = 1/w. A shrinking window contains a growing number of cycles.
    length = w**-0.5
    for side, (lo, hi) in zip(("pre", "post"), SAFE):
        mask = (u >= lo) & (u <= hi)
        x = u[mask]
        if np.min(np.linalg.svd(d[mask], compute_uv=False)) < 0.1:
            raise ValueError("Unsafe inverse displacement on shear interval")
        b = v[mask] @ np.linalg.inv(d[mask])
        sigma = (b + transpose(b) - np.trace(b, axis1=1, axis2=2)[:,None,None]*np.eye(2))/2
        energy = integral(np.sum(sigma**2, axis=(1, 2)), step)
        target = np.asarray(envelope(j.asarray(x)))**2
        reference = integral(target, step)
        stats[side + "_integral"] = energy[-1]
        stats[side + "_target"] = reference[-1]
        stats[side + "_primitive_error"] = np.max(abs(energy - reference))
        start = x[x + length <= hi]
        avg = (np.interp(start + length, x, energy) - energy[:len(start)]) / length
        local_error = max(local_error, np.max(abs(avg - target[:len(start)])))
    stats["local_mean_error"] = local_error
    return stats


def measure(n, save_trace=False):
    u = np.linspace(0, LENGTH, n+1)
    ref = np.asarray(beam(0., n, averaged=True))[:, 0, 0, 0]
    focus = crossing(u, -ref)
    rows = []
    trace = {"u": u, "limit": ref}
    for w in FREQUENCIES:
        d, v = np.asarray(beam(float(w), n)).transpose(1, 0, 2, 3)
        first, last = foci(u, d, v, focus)
        err = np.linalg.norm(d - ref[:, None, None]*np.eye(2), axis=(1, 2))
        rows.append(dict(w=w, n=n, max_frobenius=err.max(), focus_limit=focus,
                         focus_1=first, focus_2=last,
                         wronskian=np.max(abs(transpose(d)@v - transpose(v)@d)),
                         **shear_tests(u, d, v, w)))
        if w in (16, 64, 256):
            trace[f"D11_{w}"] = d[:, 0, 0]
            trace[f"D21_{w}"] = d[:, 1, 0]
    if save_trace:
        with (OUT / "pulse_trace.csv").open("w") as f:
            np.savetxt(f, np.column_stack(list(trace.values()))[::128],
                       delimiter=",", header=",".join(trace), comments="", fmt="%.11g")
    return rows


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    records = [r for n in STEPS for r in measure(n, n == STEPS[-1])]
    with (OUT / "pulse.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
