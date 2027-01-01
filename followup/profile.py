"""Refinement, horizon tuning, and export of null-ray profiles for the §9 solution."""
import csv
import numpy as np
from sphere import OUT, primary, exterior, tune, tune_primary


def run():
    empty = primary(0.,tol=1e-12)
    np.testing.assert_allclose([empty['c'],empty['R'],empty['l'],empty['kappa']],
                               [-2,2,.5,1], atol=1e-9, rtol=0)
    a = tune_primary(.1,tol=1e-12)
    print("Atomic reference amplitude",a,flush=True)
    records = []
    for width,n in [(0.,1),(.01,16),(.01,32),(.01,64),(.01,128),(.01,256),(.001,64),(.0001,64)]:
        s = primary(a,width,n,tol=1e-12)
        records.append([a,width,n,s['c'],s['kappa'],s['R'],s['l'],s['constraint']])
        if n==128:
            np.savetxt(OUT/"primary.csv",s["trace"],delimiter=",",comments="",
                       header="y,V,k,l,R,N,constraint")
    np.savetxt(OUT/"primary_refinement.csv",records,delimiter=",",comments="",
               header="a,width,n,c,kappa,R,l,constraint")
    ref = []
    configs = [(32,16,.1,1e-11,28), (64,24,.1,1e-12,28), (128,32,.1,1e-12,28),
               (128,32,.05,1e-12,28), (128,32,.025,1e-12,28), (128,32,.1,1e-11,32),
               (256,48,.1,5e-13,32)]
    for target in [1.,.007]:
        for n,n2,dx,tol,end in configs:
            s = primary(a,.01,n,tol=tol,end=end)
            strength, result = tune(s,target,rho=.1,n2=n2,dx=dx,tol=tol)
            trace = result["trace"]
            if not np.all((trace[:,3] > 0) & (trace[:,3] < 1)):
                raise ValueError("P left the regular region")
            residual = np.max(abs(trace[:,9]))
            ratio = result['chi']/s['kappa']
            print(target,n,n2,dx,tol,ratio,result['Y'],residual,flush=True)
            if (n,n2,dx,tol)==(128,32,.1,1e-12):
                tag = "matched" if target==1 else "asymmetric"
                np.savetxt(OUT/f"{tag}.csv",trace,delimiter=",",comments="",
                           header="w,y,q,P,k,log_R,primary,secondary,G,G_over_q")
                z = exterior(s,strength,.1,n2,dx,tol,1.5*trace[-1,0])
                if abs(z['chi']-result['chi'])>1e-8:
                    raise ValueError("Outer endpoint unstable")
            ref.append(dict(target=target,n=n,n2=n2,dx=dx,tol=tol,end=end,c=s["c"],
                            kappa=s["kappa"],log_strength=strength,Y=result["Y"],
                            chi=result["chi"],ratio=ratio,tail=result['tail'],
                            secondary_at_cut=trace[0,7],max_constraint=residual))
        with (OUT/"horizons.csv").open("w",newline="") as f:
            w = csv.DictWriter(f, fieldnames=ref[0])
            w.writeheader()
            w.writerows(ref)


if __name__ == "__main__":
    run()
