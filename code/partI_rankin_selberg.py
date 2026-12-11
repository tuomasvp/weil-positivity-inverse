import numpy as np, math, sys
from scipy.linalg import eigh
from scipy.special import digamma
from scipy.optimize import minimize
sys.path.insert(0,'/mnt/user-data/outputs/code')
from weil import F_basis, build_pole_projector, delta_coefficients, poly_mul, E4_coefficients, primes_to
print("="*72)
print("RUN 1: WEIGHT-24 RANKIN-SELBERG LIFT  L(s, F x F) = zeta(s) L(s, Sym^2 F)")
print("="*72)
# weight 24 eigenforms
Nq=320
D=delta_coefficients(Nq); E4=E4_coefficients(Nq)
E43=poly_mul(poly_mul(E4,E4,Nq),E4,Nq)
b1=poly_mul(E43,D,Nq); b2=poly_mul(D,D,Nq)
g1=[b1[i]-b1[2]*b2[i] for i in range(Nq)]; g2=b2
lp=540.0+12.0*math.sqrt(144169.0); lm=540.0-12.0*math.sqrt(144169.0)
Fp=[g1[i]+lp*g2[i] for i in range(160)]; Fm=[g1[i]+lm*g2[i] for i in range(160)]
a,M,T,Nt=1.8,40,250.0,4000
dt=T/Nt; tg=(np.arange(Nt)+0.5)*dt
# Rankin-Selberg F x F for weight k: degree 4, Gamma factors Gamma_C(s+k-1) Gamma_C(s)
# analytic normalisation: archimedean symbol = 2[Re psi(k-1+it)-log2pi] + 2[Re psi(1/2+it)-log2pi]
k=24
W_rs=2.0*(np.real(digamma((k-1)+1j*tg))-np.log(2*np.pi))+2.0*(np.real(digamma(0.5+1j*tg))-np.log(2*np.pi))
print(f"  W_FxF(0) = {W_rs[0]:+.4f}   (raw symbol is strongly NEGATIVE)")
Fb=F_basis(tg,M,a)
for proj in [False,True]:
    P=build_pole_projector(M,a) if proj else np.eye(M)
    Fpj=P.T@Fb
    Qi=(dt/np.pi)*(Fpj*W_rs)@Fpj.T
    lmin=float(eigh(Qi,eigvals_only=True)[0])
    print(f"  pole projection {'ON ':s} -> lam_min(Q_inf) = {lmin:+.4f}" if proj
          else f"  pole projection OFF -> lam_min(Q_inf) = {lmin:+.4f}")
# L(s,FxF) has a pole (from zeta factor) -> projection required
P=build_pole_projector(M,a); Fpj=P.T@Fb
Qi=(dt/np.pi)*(Fpj*W_rs)@Fpj.T
ps=primes_to(math.exp(2*a))
def theta(co,p): return math.acos(float(np.clip(co[p]/(2.0*p**((k-1)/2)),-1,1)))
th_p=np.array([theta(Fp,p) for p in ps]); th_m=np.array([theta(Fm,p) for p in ps])
# FxF Dirichlet coefficients: a_{FxF}(p^m) = |sum of 4 Satake|; for F x F the local
# params are {e^{2i th}, 1, 1, e^{-2i th}} -> coefficient 2cos(2 m th) + 2
def build(th):
    pw=np.zeros_like(tg)
    for i,p in enumerate(ps):
        m=1
        while p**m<=math.exp(2*a):
            c=2.0*math.cos(2*m*th[i])+2.0
            pw+=(c*math.log(p)/math.sqrt(p**m))*np.cos(tg*math.log(p**m)); m+=1
    return Qi-(2.0*dt/np.pi)*(Fpj*pw)@Fpj.T
print(f"\n  lam_min at TRUE F+ angles: {float(eigh(build(th_p),eigvals_only=True)[0]):+.6f}")
print(f"  lam_min at TRUE F- angles: {float(eigh(build(th_m),eigvals_only=True)[0]):+.6f}")
def loss(th):
    e=eigh(build(th),eigvals_only=True); n=e[e<0]
    return float(np.sum(n**2)) if len(n) else 0.0
rng=np.random.default_rng(11); hits=0; cf=0
print("\n  blind recovery, 5 random starts:")
for s in range(5):
    x0=rng.uniform(0.2,np.pi-0.2,size=len(ps))
    r=minimize(loss,x0,method='L-BFGS-B',bounds=[(0.01,np.pi-0.01)]*len(ps),
               options={'maxiter':250,'ftol':1e-16})
    ep=np.mean(np.abs(r.x-th_p)); em=np.mean(np.abs(r.x-th_m))
    e=eigh(build(r.x),eigvals_only=True)[0]
    tag="HIT" if min(ep,em)<0.02 else ("counterfeit PSD" if e>-1e-6 else "trap")
    if tag=="HIT": hits+=1
    elif tag=="counterfeit PSD": cf+=1
    print(f"    start {s+1}: loss={r.fun:.2e} lam_min={e:+.6f} err(F+)={ep:.4f} err(F-)={em:.4f} [{tag}]")
print(f"  -> hits {hits}/5, counterfeit PSD {cf}/5")
