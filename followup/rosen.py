"""Exact Rosen vacuum example, Paper III §1.2, equations (1.4)–(1.6)."""
import numpy as np
from scipy.integrate import solve_ivp
from sphere import OUT


def beam(N, precision=1e-11):
    # Simultaneously solve for a, a', the two integrals of 1/R²,
    # and independent Jacobi initial value problems in parallel frames.
    def rhs(u,x):
        a,b,_,_,j,p,k,q = x
        w = np.sin(N*u)/N
        c = np.cos(N*u)
        tidal = 2*c*b/a-N*N*w  # R+'' / R+ = - R-'' / R-
        return b,-c*c*a,np.exp(-2*w)/a**2,np.exp(2*w)/a**2,p,tidal*j,q,-tidal*k
    u = np.linspace(0,1.8,7201)
    sol = solve_ivp(rhs,(0,1.8),[1,0,0,0,0,1,0,1],method='DOP853',rtol=precision,
                    atol=precision*.01,t_eval=u,max_step=.4/N)
    if not sol.success or sol.y[0].min()<=0:
        raise ValueError("Rosen solution not regular")
    a,b = sol.y[:2]
    w = np.sin(N*u)/N
    rad = a*np.exp(np.array([w,-w]))
    J = rad*sol.y[2:4]
    speed = np.cos(N*u)
    rate = (b/a+np.array([speed,-speed]))*J+1/rad
    residual = np.max(abs(J-sol.y[[4,6]]))
    d_residual = np.max(abs(rate-sol.y[[5,7]]))
    expected = np.sqrt(2)*np.sin(u/np.sqrt(2))
    d_expected = np.cos(u/np.sqrt(2))
    shear = .5*(rate[0,1:]/J[0,1:]-rate[1,1:]/J[1,1:])**2
    mean = np.trapezoid(shear[u[1:]>=.4],u[1:][u[1:]>=.4])/1.4
    stats = [N,np.max(abs(J-expected)),np.max(abs(rate-d_expected)),mean,residual,d_residual]
    trace = np.column_stack((u,J.T,expected,rate.T,d_expected))
    return trace,stats


if __name__ == "__main__":
    rows = []
    for N in (8,16,32,64,128,256,512):
        trace, stats = beam(N)
        print(stats)
        rows.append(stats)
        if N in (8,32,128):
            np.savetxt(OUT/f"beam{N}.csv",trace[::4],delimiter=",",comments="",
                header="u,Jplus,Jminus,Jlimit,rate_plus,rate_minus,rate_limit")
    np.savetxt(OUT/"beam_convergence.csv",rows,delimiter=",",comments="",
               header="N,max_width_error,max_rate_error,mean_shear_squared,width_check,rate_check")
