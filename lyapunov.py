"""lyapunov.py -- numerical support for the count 1 for F2 in "Global meromorphic first integrals of
Berry's six planar forces".  Not part of any proof.

Requires numpy and scipy.  Run: python3 -I lyapunov.py   (several minutes)
Largest Lyapunov exponent (Benettin method: tangent vector renormalised every 10 time units, DOP853,
rtol 1e-10, atol 1e-12, T = 3000) for 54 orbits of F2 = G + (2xy - y^2, 2xy - x^2) started at x = 0
with p = v_x in {1, 2, 4}, y in {0, 0.5, 1, 1.5, -1, 2}, v = v_y in {0, 0.7, -1.2}.  An orbit that
leaves the box |coordinates| <= 50 is reported as unbounded (nan).  Regular orbits give values near
log(T)/T, about 0.003; clearly larger values on bounded orbits indicate chaos.  dH is the drift of
Berry's H2 = (p^2 - v^2)/2 + (x^4 - y^4)/4 + x y^2 - y x^2."""
import numpy as np
from scipy.integrate import solve_ivp
def rhs(t,S):
    x,y,p,v = S[:4]; dx,dy,dp,dv = S[4:]
    J = np.array([[0,0,1,0],[0,0,0,1],
                  [-3*x**2+2*y, 2*x-2*y, 0,0],
                  [2*y-2*x, 2*x-3*y**2, 0,0]])
    return np.concatenate([[p,v,-x**3+2*x*y-y**2,-y**3+2*x*y-x**2], J@np.array([dx,dy,dp,dv])])
H2 = lambda s: (s[2]**2-s[3]**2)/2+(s[0]**4-s[1]**4)/4+s[0]*s[1]**2-s[1]*s[0]**2
def lyap(s0,T=3000,dt=10):
    S = np.concatenate([s0,[1e-0,0.3,0.2,0.1]]); S[4:]/=np.linalg.norm(S[4:])
    acc=0.0; t=0
    while t<T:
        sol = solve_ivp(rhs,[t,t+dt],S,method='DOP853',rtol=1e-10,atol=1e-12)
        S = sol.y[:,-1]; n=np.linalg.norm(S[4:]); acc+=np.log(n); S[4:]/=n; t+=dt
        if np.max(np.abs(S[:4]))>50: return np.nan, S
    return acc/T, S
rows=[]
for vx in [1.0, 2.0, 4.0]:
    for y0 in [0.0, 0.5, 1.0, 1.5, -1.0, 2.0]:
        for vy in [0.0, 0.7, -1.2]:
            s0 = np.array([0.0,y0,vx,vy])
            lam,S = lyap(s0)
            rows.append((vx,y0,vy,H2(s0),lam, abs(H2(S[:4])-H2(s0))))
            print(f'vx={vx} y0={y0:+.1f} vy={vy:+.1f} H2={H2(s0):+.3f}  lambda~{lam:.4f}  dH={rows[-1][-1]:.1e}', flush=True)

lam = np.array([r[4] for r in rows])
print()
print(f'bounded orbits: {np.sum(~np.isnan(lam))} of {len(rows)}; exponent > 0.05 on {np.sum(lam > 0.05)} of them; '
      f'range of those: {np.nanmin(lam[lam > 0.05]):.3f} to {np.nanmax(lam):.3f}; max |dH| = {max(r[5] for r in rows):.1e}')
s0 = np.array([0.0, 1.0, 1.0, 0.0]); lb, _ = lyap(s0)
print(f"Berry's initial data (x, y, v_x, v_y) = (0, 1, 1, 0): lambda ~ {lb:.4f}")
