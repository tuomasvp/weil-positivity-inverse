import numpy as np, sys
from scipy.linalg import eigh
from scipy.special import digamma
from scipy.optimize import minimize
sys.path.insert(0,'/mnt/user-data/outputs/code')
from weil import F_basis, build_pole_projector
def von_mangoldt_weights(N):
    c=np.zeros(N-1)
    for n in range(2,N+1):
        t=n; pf=None
        for p in range(2,n+1):
            if t%p==0:
                pf=p
                while t%p==0: t//=p
                break
        if t==1 and pf is not None: c[n-2]=np.log(pf)/np.sqrt(n)
    return c
N_int=24; c_true=von_mangoldt_weights(N_int)
T_cut,N_t=250.0,3000; dt=T_cut/N_t
t_grid=(np.arange(N_t)+0.5)*dt
W_t=np.real(digamma(0.25+0.5j*t_grid))-np.log(np.pi)
cos_n_all=np.array([np.cos(t_grid*np.log(n)) for n in range(2,N_int+1)])
x_ladder=[4.5,6.5,8.5,10.5,13.5,16.5,20.5,24.5]
windows=[]
for x_val in x_ladder:
    a_val=0.5*np.log(x_val); M_val=max(20,int(18*a_val+8))
    Fp=build_pole_projector(M_val,a_val).T@F_basis(t_grid,M_val,a_val)
    Qi=(dt/np.pi)*(Fp*W_t)@Fp.T
    n_max=min(N_int,int(np.floor(x_val)))
    Qs=np.array([(2.0*dt/np.pi)*(Fp*cos_n_all[n-2])@Fp.T for n in range(2,n_max+1)])
    windows.append((x_val,a_val,n_max,Qi,Qs,Fp))
def obj(c,eps=1e-6):
    tot=-eps*float(np.sum(c)); g=np.full_like(c,-eps)
    for x,a,nm,Qi,Qs,_ in windows:
        k=nm-1
        ev,vec=eigh(Qi-np.tensordot(c[:k],Qs,axes=([0],[0])))
        nmask=ev<0.0
        if not np.any(nmask): continue
        ne=ev[nmask]; nv=vec[:,nmask]
        tot+=0.5*float(np.sum(ne**2))
        g[:k]-=np.tensordot(Qs,(nv*ne)@nv.T,axes=([1,2],[0,1]))
    return tot,g
c=np.full(N_int-1,0.25)
for eps in [1e-4,1e-6]:
    c=minimize(lambda z:obj(z,eps),c,method='L-BFGS-B',jac=True,
               bounds=[(0.0,5.0)]*(N_int-1),options={'maxiter':2500,'ftol':1e-26,'gtol':1e-14}).x
epsf=1e-6; dual=0.0; phi=np.zeros(N_int-1); ranks=[]
for x,a,nm,Qi,Qs,_ in windows:
    k=nm-1
    ev,vec=eigh(Qi-np.tensordot(c[:k],Qs,axes=([0],[0])))
    nmask=ev<0.0
    if not np.any(nmask): ranks.append(0); continue
    ne=ev[nmask]; nv=vec[:,nmask]
    Y=-(1.0/epsf)*((nv*ne)@nv.T)
    ranks.append(int(np.sum(nmask)))
    dual+=float(np.sum(Qi*Y))
    phi[:k]+=np.tensordot(Qs,Y,axes=([1,2],[0,1]))
pri=float(np.sum(c)); tru=float(np.sum(c_true))
print("=== DUAL CERTIFICATE & STRONG DUALITY (n = 2..20) ===")
print(f"Primal sum(c_n) [2..24]: {pri:.6f}  (true sum {tru:.6f})")
print(f"Dual   sum_j Tr(Q_inf Y): {dual:.6f}")
print(f"Relative duality gap:     {abs(dual-pri)/pri:.2e}")
print(f"Active dual ranks:        {ranks}")
print(f"\n{'n':>3} {'c_n primal':>12} {'Phi_dual(n)':>13} {'slack':>12}  class")
for n in range(2,21):
    cls="PRIME/PWR" if c_true[n-2]>0 else "composite"
    print(f"{n:3d} {c[n-2]:12.6f} {phi[n-2]:13.6f} {phi[n-2]-1.0:+12.6f}  {cls}")
