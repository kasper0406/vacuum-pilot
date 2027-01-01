"""Cross-check the sub-grid splitting at w = 512 with adaptive dense output."""
import json
from math import cos, sin
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expit

OUT = Path(__file__).resolve().parents[1] / "results"


def adaptive_roots(w):
    # Independent first-order system. Position variables are followed by velocities.
    def rhs(u, y):
        z = min(u, 7-u)
        f = 0. if z <= 0 else 1. if z >= 1 else expit(1/(1-z) - 1/z)
        theta = 0.74 + 1.2*u
        a, b = w*f*cos(w*u)*np.array([cos(theta), sin(theta)])
        x, y1, x2, y2 = y[:4]
        return [*y[4:], a*x+b*x2, a*y1+b*y2, b*x-a*x2, b*y1-a*y2]

    sol = solve_ivp(rhs, (0., 4.55), [0., 0., 0., 0., 1., 0., 0., 1.],
                    rtol=2e-12, atol=1e-13, method="DOP853", dense_output=True,
                    max_step=np.pi/(4*w))
    if not sol.success:
        raise RuntimeError(sol.message)

    def eigenvalues(x):
        d, v = sol.sol(x).reshape(2, 2, 2)
        r = np.linalg.solve(v.T, d.T)
        return np.linalg.eigvalsh((r+r.T)/2)

    roots = sorted(brentq(lambda x: eigenvalues(x)[k], 4.40, 4.55, xtol=1e-14)
                   for k in (0, 1))
    # Resolve the sign change between the two roots without relying on eigenvalue sorting.
    mid = sum(roots)/2
    dets = [float(np.linalg.det(sol.sol(s)[:4].reshape(2, 2))) for s in (4.40, mid, 4.55)]
    if not (dets[0] > 0 and dets[1] < 0 and dets[2] > 0):
        raise ValueError("The two simple crossings were not bracketed")
    return dict(w=w, roots=roots, split=roots[1]-roots[0], determinants=dets,
                steps=len(sol.t)-1)


if __name__ == "__main__":
    result = adaptive_roots(512)
    print(result)
    OUT.mkdir(exist_ok=True)
    (OUT / "roots.json").write_text(json.dumps(result, indent=2) + "\n")
