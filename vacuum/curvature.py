"""An independent fourth-order, full-metric check of the curvature diagnostic."""
import csv
from pathlib import Path

import jax
import jax.numpy as j
import numpy as np

from experiment import run, incoming

OUT = Path(__file__).resolve().parents[1] / "results"
RESOLUTIONS = (160, 320, 640, 1280)


def contract(g, dg, ddg):
    """Return R_abcd R^abcd and Ricci, with derivative indices first (after batch)."""
    inv = np.linalg.inv(g)
    # First-kind Christoffel symbols, Gamma[a,b,c] = g[a,i] Gamma^i_bc.
    gamma = (dg.transpose(0, 2, 1, 3) + dg.transpose(0, 2, 3, 1) - dg)/2
    # Lowered R_abcd. All four spacetime coordinates are retained.
    r = (ddg.transpose(0, 3, 1, 2, 4) + ddg.transpose(0, 1, 3, 4, 2)
         - ddg.transpose(0, 3, 1, 4, 2) - ddg.transpose(0, 1, 3, 2, 4))/2
    product = np.einsum("nij,nibc,njad->nabcd", inv, gamma, gamma, optimize=True)
    r += product - product.swapaxes(3, 4)
    ricci = np.einsum("nac,nabcd->nbd", inv, r)
    raised = r
    for _ in range(4):
        raised = np.einsum("nia,nabcd->nbcdi", inv, raised)
    return np.sum(raised*r, axis=(1, 2, 3, 4)), ricci


def exact_kp(x):
    u, v, _, _ = x
    a, b = j.sqrt(1-u*u), j.sqrt(1-v*v)
    area = 1-u*u-v*v
    e = ((a+v)*(b+u)/(a-v)/(b-u))
    uv = -(area**1.5)/(a*b*(u*v+a*b)**2)
    return j.array([[0., uv, 0., 0.], [uv, 0., 0., 0.],
                    [0., 0., area*e, 0.], [0., 0., 0., area/e]])


def exact_curvature(metric, points):
    """Automatic differentiation of a supplied 4D metric for analytic controls."""
    def jets(x):
        d = jax.jacfwd(metric)
        return metric(x), d(x).transpose(2, 0, 1), jax.jacfwd(d)(x).transpose(2, 3, 0, 1)
    return contract(*map(np.asarray, jax.jit(jax.vmap(jets))(j.asarray(points))))


def stencil(R, V, M, h, i, k):
    # Build g only on a 5x5 neighborhood of each selected point.
    offset = np.arange(-2, 3)
    ix = i[:, None, None] + offset[None, :, None], k[:, None, None] + offset[None, None, :]
    g = np.zeros((len(i), 5, 5, 4, 4))
    g[..., 0, 1] = g[..., 1, 0] = -np.exp(-M[ix])
    g[..., 2, 2] = R[ix]*np.exp(V[ix])
    g[..., 3, 3] = R[ix]*np.exp(-V[ix])
    d1 = np.array([1., -8., 0., 8., -1.])/(12*h)
    d2 = np.array([-1., 16., -30., 16., -1.])/(12*h*h)
    dg = np.zeros((len(i), 4, 4, 4))
    ddg = np.zeros((len(i), 4, 4, 4, 4))
    for axis, line in enumerate((g[:, :, 2], g[:, 2, :])):
        dg[:, axis] = np.einsum("i,nijk->njk", d1, line)
        ddg[:, axis, axis] = np.einsum("i,nijk->njk", d2, line)
    ddg[:, 0, 1] = ddg[:, 1, 0] = np.einsum("i,j,nijab->nab", d1, d1, g)
    return contract(g[:, 2, 2], dg, ddg)


def compare():
    lo, hi = 0., 0.15
    for _ in range(34):
        a = (lo + hi)/2
        if float(incoming(1280, a)[0][-1]) > 0.525:
            lo = a
        else:
            hi = a
    # Fixed physical locations on every mesh, ending at (.95 L, .95 L).
    p, q = np.indices((19, 19)).reshape(2, -1) + 1
    exact, ric = exact_curvature(exact_kp, np.c_[p, q, 0*p, 0*p]*(0.66/20))
    np.testing.assert_allclose(ric, 0., atol=1e-10)
    rows = []
    for n in RESOLUTIONS:
        i, k = p*(n//20), q*(n//20)
        for label, amp, sign in (("KP", None, 1), ("same", a, 1), ("opposite", a, -1)):
            u, R, V, M, K, _ = run(n, amp, sign)
            independent, ricci = stencil(R, V, M, u[1], i, k)
            original = K[i, k]
            scale = np.max(abs(independent))
            rows.append(dict(case=label, n=n, max_abs_K=scale,
                             scaled_max_diff=np.max(abs(independent-original))/scale,
                             max_abs_Ricci=np.max(abs(ricci)),
                             u_last=u[i[-1]], K_warp=original[-1], K_full=independent[-1],
                             exact_scaled_error=(np.max(abs(independent-exact))/np.max(abs(exact))
                                                 if label == "KP" else "")))
    return rows


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    records = compare()
    with (OUT / "curvature.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
