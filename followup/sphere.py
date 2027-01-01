"""Paper III §9. Radial self-similar Einstein–massless-Vlasov shooting in double precision."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
E = np.sqrt(3.)


def quadrature(n):
    z, w = np.polynomial.legendre.leggauss(n)
    u = (z+1)/2
    w *= np.exp(8 - 2/(u*(1-u)))
    return u, w/w.sum()


def primary(a, width=0., n=1, tol=1e-10, end=28):
    """Descend in V through the turns with d=sqrt(e_new^2 - V) on each piece.

    Y=(y, log R, l, k, log M+, log M-). The d factor cancels the 1/d in (9.12).
    The last step takes d=e*(1-exp(-t)) to resolve the incoming tail.
    """
    u, wt = quadrature(n)
    e = E+width*u[::-1]
    strength = a*wt[::-1]
    if n > 1 and not width:
        raise ValueError("use one node for the atomic limit")
    y = -1-np.sqrt(1+e[0]**2)
    state = np.r_[y, np.log(-y), -1/y, y+1, np.zeros(2*n)]
    record = []
    def stop(t, state):
        return -state[3] - 1e-6
    stop.terminal = True
    for i, en in enumerate(e):
        last = i == n-1
        other = e[:i+1]
        def terms(t, x):
            y, r, l, k = x[:4]
            dn = -en*np.expm1(-t) if last else t
            der = en*np.exp(-t) if last else 1.
            v = (en+dn)*der if last else (en-dn)*(en+dn)
            d = np.sqrt((other-en)*(other+en) + dn*dn)
            zp = other+d
            zm = v/zp
            ratio = np.ones_like(d)
            ratio[:-1] = dn/d[:-1]
            hp, hm = np.exp(2*r + x[4:].reshape(2, n)[:, :i+1])*strength[:i+1]
            return v, dn, der, zp, zm, ratio, hp, hm
        def rhs(t, x):
            y, r, l, k = x[:4]
            v, dn, der, zp, zm, ratio, hp, hm = terms(t, x)
            factor = der/(-k)
            C = ratio @ (hp+hm)
            D = ratio @ (hp/zp**2 + hm/zm**2)
            result = np.zeros_like(x)
            result[:4] = dn, -l*dn, l*l*dn-D, (-2+3*(2*l+v*l*l))*dn+3*C
            result[4:5+i] = 2*ratio/zp
            result[4+n:5+n+i] = -2*ratio/zm
            return factor * result
        finish = end if last else np.sqrt((en-e[i+1])*(en+e[i+1]))
        sol = solve_ivp(rhs, (0., finish), state, events=stop, method='DOP853',
                        rtol=tol, atol=tol*.01, max_step=.25 if last else finish/2)
        if not sol.success:
            raise RuntimeError(sol.message)
        if len(sol.t_events[0]):
            return None
        for t, x in zip(sol.t, sol.y.T):
            v, dn, _, zp, zm, ratio, hp, hm = terms(t, x)
            y, r, l, k = x[:4]
            N = other @ (hp-hm)
            constraint = max(abs(k+1+v*l-N),
                             abs(1-2*l-v*l*l-2*l*N-2*np.sum(hp/zp-hm/zm)))
            record.append([y, v, k, l, np.exp(r), N, constraint])
        state = sol.y[:, -1]
    return dict(c=y, kappa=-k, R=np.exp(r), l=l, e=e, weights=e*hp,
                trace=np.array(record), constraint=max(row[-1] for row in record))


def tune_primary(kappa, **kw):
    def residual(a):
        s = primary(a, **kw)
        return (0 if s is None else s["kappa"]) - kappa
    root = brentq(residual, 0., .1, xtol=2e-15)
    if abs(residual(root)) > 1e-8:
        raise ValueError("Unresolved primary shot")
    return root


def launch(s, dx=.1, tol=1e-11, rho=0., n2=1):
    """Continue the transverse primary from c by dx in y. Set w=0 at this cut."""
    e = s['e']
    sigma = rho/(1.1+.8*quadrature(n2)[0])
    def rhs(x, z):
        q, l, logR = z[:3]
        d = np.sqrt(e*e+2*q)
        zp = e+d
        H = s['weights']*np.exp(z[3:3+len(e)])
        D = np.sum(H/(e*d*zp**2))
        b = np.sqrt(1+2*q*sigma**2)
        return np.r_[1-2*q*l-H.sum(), l*l-D, -l, 2/(d*zp)-2*l, -2*sigma**2/(b*(1+b))]
    initial = np.r_[0., s['l'], np.log(s['R']), np.zeros(len(e)+n2)]
    start = solve_ivp(rhs, (0., dx), initial, method='DOP853', atol=tol*.01,
                  rtol=tol, max_step=.01)
    if not start.success:
        raise RuntimeError(start.message)
    z = start.y[:, -1]
    q, l, logR = z[:3]
    return np.r_[s['c']+dx, np.log(q), 1-q*l, logR, z[3:]]


def exterior(s, log_strength=None, rho=0., n2=1, dx=.1, tol=1e-10, end=200., seed=None):
    """Equations (9.17)–(9.21). N+ and I are weighted primary and secondary terms.

    log_strength is log(a_secondary) in the gauge w=0 at the launch cut.
    Integrate logs of the primary factors, q and exp(w)R to resolve the late tail.
    """
    u, weights = quadrature(n2)
    sigma = rho/(1.1+.8*u)
    e, mu = s['e'], s['weights']
    n = len(e)
    if seed is None:
        seed = launch(s, dx, tol, rho, n2)
    # Evolve P/q so that both P and q may tend to zero without loss of relative precision.
    init = seed.copy()
    init[2] /= np.exp(init[1])
    def parts(w, z):
        y, logq, ratio, logR = z[:4]
        q = np.exp(logq)
        P = ratio*q
        d = np.sqrt(e*e+2*q)
        zp = e+d
        hp = mu*np.exp(z[4:4+n])
        I = weights*np.exp(log_strength+2*logR+z[4+n:]) if log_strength is not None else weights*0.
        b = np.sqrt(1+2*q*sigma**2)
        h = (1+b)/2
        k = 1-2*P+hp.sum()-I.sum()
        return q, P, hp, d, zp, I, b, h, k
    def rhs(w, z):
        q, P, hp, d, zp, I, b, h, k = parts(w, z)
        Lp = np.sum(hp*q*q/(e*d*zp*zp))
        Jm = np.sum(I*q*q*sigma**4/(4*b*h*h))
        ratio_dot = mu @ np.exp(z[4:4+n]-z[1]) + (Lp+Jm)/max(q,1e-300) - P*z[2]
        return np.concatenate(([q, -k, ratio_dot, P], 2*(P-1+q/(d*zp)), -q*sigma**2/(b*h)))
    def stop(w,z):
        return 1-z[2]*np.exp(z[1])
    stop.terminal = True
    def tail(w,z):
        return z[1]+60.
    tail.terminal = True
    sol = solve_ivp(rhs, (0.,end), init, method='DOP853', events=(stop,tail),
                    rtol=tol, atol=tol*1e-3)
    if not sol.success:
        raise RuntimeError(sol.message)
    if len(sol.t_events[0]):
        return None
    curve = []
    for w,z in zip(sol.t, sol.y.T):
        q, P, hp, d, zp, I, b, h, k = parts(w, z)
        # Eq. 9.10 multiplied by q, rearranged to avoid h-1 cancellation.
        G = q-2*(1-P)*(P+hp.sum())-2*q*np.sum(hp/(e*zp))-2*np.sum(I*(P+q*sigma**2/(2*h)))
        curve.append([w,z[0],q,P,k,z[3]-w,hp.sum(),I.sum(),G,G/q])
    return dict(chi=k, Y=z[0], tail=max(q,abs(P)), trace=np.array(curve))


def tune(s, ratio, rho=0., n2=1, dx=.1, tol=1e-10):
    target = s['kappa']*ratio
    seed = launch(s, dx, tol, rho, n2)
    def shoot(b, end):
        return exterior(s,b,rho,n2,dx,tol,end,seed)
    def residual(b):
        r = shoot(b,80.+32/target)
        return (0 if r is None else r['chi']) - target
    limit = 180. + 20/s['kappa']
    baseline = shoot(None, limit)
    if baseline is None or abs(baseline["chi"]-1) > 1e-8 or baseline["tail"]>1e-8:
        raise ValueError("Primary continuation failed")
    scale = -2*(baseline['trace'][-1,0]+baseline['trace'][-1,5])
    b = brentq(residual, scale-8., scale+2., xtol=2e-12)
    r = shoot(b,80.+32/target)
    if r is None or abs(r["chi"]/target-1)>2e-5 or r["tail"] > target*1e-6:
        raise ValueError("Unresolved secondary shot")
    return b, r
