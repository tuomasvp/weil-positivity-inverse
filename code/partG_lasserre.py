import numpy as np
from scipy.linalg import eigh
from scipy.special import digamma
from scipy.optimize import minimize

def F_basis(t, M, a):
    t = np.asarray(t, dtype=float)
    out = np.zeros((M,) + t.shape)
    out[0] = np.sqrt(2 * a) * np.sinc(t * a / np.pi)
    for k in range(1, M):
        w = k * np.pi / a
        diff = t - w
        term1 = np.where(np.abs(diff) < 1e-10, a, np.sin(diff * a) / np.where(np.abs(diff) < 1e-10, 1.0, diff))
        summ = t + w
        term2 = np.where(np.abs(summ) < 1e-10, a, np.sin(summ * a) / np.where(np.abs(summ) < 1e-10, 1.0, summ))
        out[k] = (term1 + term2) / np.sqrt(a)
    return out
tau_p = {2:-24,3:252,5:4830,7:-16744,11:534612,13:-577738,17:-6905934,19:10661420,23:18643272,29:128406630,31:-52843168}
primes = sorted(tau_p.keys())
x_true = {p: tau_p[p]/(2.0*(p**5.5)) for p in primes}
a, M = 1.8, 40
T_cut, N_t = 250.0, 3500
dt = T_cut/N_t
t_grid = (np.arange(N_t)+0.5)*dt
F_mat = F_basis(t_grid, M, a)
W_gl2 = 2.0*(np.real(digamma(6.0+1j*t_grid))-np.log(2.0*np.pi))
Q_inf = (dt/np.pi)*(F_mat*W_gl2)@F_mat.T
max_n = np.exp(2*a)
Q_pm = {}
for p in primes:
    m = 1
    while p**m <= max_n:
        w_t = (2.0*np.log(p)/np.sqrt(p**m))*np.cos(t_grid*m*np.log(p))
        Q_pm[(p,m)] = (2.0*dt/np.pi)*(F_mat*w_t)@F_mat.T
        m += 1
idx_map = {}; ptr = 0
for p, deg in [(2,6),(3,4),(5,2)]+[(p,1) for p in primes[3:]]:
    idx_map[p] = (ptr, deg); ptr += deg
N_vars = ptr
print(f"max m per prime: {sorted(set((p,max(m for (q,m) in Q_pm if q==p)) for p in primes))}")
def psd(mat):
    ev, vec = eigh(mat); neg = ev < 0.0
    if not np.any(neg): return 0.0, np.zeros_like(mat), ev[0]
    ne = ev[neg]; nv = vec[:, neg]
    return 0.5*float(np.sum(ne**2)), (nv*ne)@nv.T, ev[0]
cheb = {1:[(1,1.0)],2:[(2,2.0),(0,-1.0)],3:[(3,4.0),(1,-3.0)],4:[(4,8.0),(2,-8.0),(0,1.0)],5:[(5,16.0),(3,-20.0),(1,5.0)]}
def obj(v, treg=0.0):
    Q = Q_inf.copy()
    for (p,m), Qm in Q_pm.items():
        s, d = idx_map[p]; tv = 0.0
        for k, c in cheb[m]:
            tv += c*(1.0 if k == 0 else v[s+k-1])
        Q -= tv*Qm
    lQ, GQ, lmQ = psd(Q); tot = lQ; g = np.zeros(N_vars)
    for (p,m), Qm in Q_pm.items():
        s, d = idx_map[p]; inner = -float(np.sum(GQ*Qm))
        for k, c in cheb[m]:
            if k > 0: g[s+k-1] += inner*c
    mmin = 1e9
    for p, hd in [(2,4),(3,3),(5,2)]:
        s, d = idx_map[p]; mo = np.concatenate(([1.0], v[s:s+d]))
        H = np.array([[mo[i+j] for j in range(hd)] for i in range(hd)])
        lH, GH, eH = psd(H); tot += 10.0*lH; mmin = min(mmin, eH)
        for i in range(hd):
            for j in range(hd):
                if i+j > 0: g[s+i+j-1] += 10.0*GH[i,j]
        ld = hd-1
        L = np.array([[mo[i+j]-mo[i+j+2] for j in range(ld)] for i in range(ld)])
        lL, GL, eL = psd(L); tot += 10.0*lL; mmin = min(mmin, eL)
        for i in range(ld):
            for j in range(ld):
                if i+j > 0: g[s+i+j-1] += 10.0*GL[i,j]
                g[s+i+j+1] -= 10.0*GL[i,j]
        if treg != 0.0:
            for ke in range(2, d+1, 2):
                tot += treg*v[s+ke-1]; g[s+ke-1] += treg
    return tot, g, lmQ, mmin
v_true = np.zeros(N_vars)
for p in primes:
    s, d = idx_map[p]
    for k in range(1, d+1): v_true[s+k-1] = x_true[p]**k
lt,_,lq,lm = obj(v_true)
print(f"\nbaseline at TRUE moments: loss={lt:.2e} lmin(Q)={lq:+.8f} min(MomEv)={lm:+.8f}")
bounds = [(-1.0,1.0)]*N_vars
for p in [2,3,5]:
    s,d = idx_map[p]
    for k in range(2,d+1,2): bounds[s+k-1] = (0.0,1.0)
rng = np.random.default_rng(2026)
for lbl, v0, tr in [("pure feasibility (zero init)", np.zeros(N_vars), 0.0),
                    ("pure feasibility (rand init)", rng.uniform(-0.5,0.5,N_vars), 0.0),
                    ("trace-min (reg=1e-5)", np.zeros(N_vars), 1e-5)]:
    r = minimize(lambda v: obj(v,tr)[:2], v0, method='L-BFGS-B', jac=True, bounds=bounds,
                 options={'maxiter':2000,'ftol':1e-24,'gtol':1e-13})
    lf,_,lq2,lm2 = obj(r.x)
    xr = np.array([r.x[idx_map[p][0]] for p in primes]); xt = np.array([x_true[p] for p in primes])
    gaps = [abs(r.x[idx_map[p][0]+1]-r.x[idx_map[p][0]]**2) for p in [2,3,5]]
    print(f"\n{lbl}: nit={r.nit} lmin(Q)={lq2:+.7f} MAE(all)={np.mean(np.abs(xr-xt)):.5f} MAE(2,3,5)={np.mean(np.abs(xr[:3]-xt[:3])):.5f}")
    print(f"  rank-1 gaps |y-x^2| p=2,3,5: {[round(g,5) for g in gaps]}")
    print(f"  true [2,3,5,7,11]: {np.round(xt[:5],4)}")
    print(f"  rec  [2,3,5,7,11]: {np.round(xr[:5],4)}")
