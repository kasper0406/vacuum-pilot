"""Trace an equatorial primary ray through its turn, using dz/ds = -k z."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicHermiteSpline, PchipInterpolator
from sphere import E, OUT, primary


def orbit(trace, n=20000):
    # At unit angular momentum, energy e fixes V=2ez-z^2. The signed
    # momentum u=z-e is regular through the turn and dφ/du = -1/k.
    e = E+.005
    v, indices = np.unique(trace[:,1],return_index=True)
    y, _, k, l, R, _, _ = trace[indices].T
    u = np.linspace(-e+.02, e-1e-8, n+1)
    z = u+e
    V = (2*e-z)*z
    rad = CubicHermiteSpline(v,y,.5/k)(V)
    radius = np.exp(-CubicHermiteSpline(v,np.log(R),-.5*l/k)(V))
    slope = -1/PchipInterpolator(v,k)(V)
    phi = cumulative_simpson(slope,x=u,initial=0)
    s = cumulative_simpson(slope/z,x=u,initial=0)
    for arr in (phi,s):
        arr -= np.interp(0,u,arr)
    return np.c_[s,phi,radius,rad,z]


def radial_gap(ext, w, order=12):
    # Evaluate Y - y(w) = integral_w^infty q(v)dv without subtracting
    # almost equal coordinates. The tail has logarithmic slope -chi.
    logq = CubicHermiteSpline(ext["w"],np.log(ext["q"]),-ext["k"])
    edges = np.unique(np.r_[w,ext["w"]])
    step = np.diff(edges)/2
    node,weight = np.polynomial.legendre.leggauss(order)
    q = np.exp(logq(edges[:-1,None]+(1+node)*step[:,None]))
    tail = ext["q"][-1]/ext["k"][-1]
    integrals = step*(q@weight)
    return (np.cumsum(integrals[::-1])[::-1]+tail)[np.searchsorted(edges,w)]


if __name__ == "__main__":
    d = orbit(np.loadtxt(OUT/"primary.csv",delimiter=",",skiprows=1))
    e = orbit(primary(.030811633294444737,.01,256,tol=5e-13,end=32)["trace"])
    print("Max change under angular quadrature refinement",abs(d-e).max(axis=0))
    print("Endpoints",d[[0,-1]])
    samples = np.linspace(d[0,1],d[-1,1],501)
    out = np.stack([np.interp(samples,d[:,1],col) for col in d.T],axis=-1)
    np.savetxt(OUT/"ray.csv",out,delimiter=",",header="s,phi,rescaled_radius,y,z",comments="")
    for name in ("matched","asymmetric"):
        ext = np.genfromtxt(OUT/(name+".csv"),delimiter=",",names=True)
        s = np.geomspace(.01,280.,401)
        # On the radial ray dy/ds=q and dy/dw=q, so s=w-w_start.
        offset = 30.
        gap = radial_gap(ext,offset+s)
        np.testing.assert_allclose(gap,radial_gap(ext,offset+s,24),rtol=1e-10)
        y = ext["y"][-1]-gap
        print(name, "gap at s=100", radial_gap(ext,np.array([offset+100]))[0],
              "max y error on nodes", abs(radial_gap(ext,ext["w"][:-1])+
              ext['y'][:-1]-ext['y'][-1]).max())
        np.savetxt(OUT/(name+"_radial.csv"), np.c_[s,y,gap],
                   delimiter=",",header="s,y,distance_to_C",comments="")
