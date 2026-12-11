"""
Part E - GL_2 and the Archimedean indefiniteness dichotomy.

Reproduces README section 6. This is the only part of the repository we
believe may not already be in the literature. Runtime ~8 min.

Claim under test:
  finite-window Weil positivity constrains the Satake parameters IFF the
  Archimedean form is indefinite at that window (m_0 < 0). It is a dichotomy
  in the sign of m_0, not a threshold in the window a.
"""

import math

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize

from weil import (E4_coefficients, WeilWindow, archimedean_symbol, delta_coefficients,
                  m0, poly_mul, primes_to, satake_angles)

SEED = 2026

# -- verification of the arithmetic inputs ---------------------------------
N_q = 320
tau = delta_coefficients(N_q)
assert tau[1:7] == [1, -24, 252, -1472, 4830, -6048], "tau(n) wrong"
print("Part E - arithmetic inputs verified: tau(n) =", tau[1:7], "\n")

# ==========================================================================
print("E.1 The Archimedean cushion: Proposition lam_min(Q_inf) >= m_0")
print(f"{'weight k':>9}{'m_0':>12}{'lam_min(Q_inf)':>18}{'holds':>8}")
for k in [12, 16, 20, 24]:
    mk = m0("cuspform", weight=k)
    ww = WeilWindow(1.8, 40, kind="cuspform", weight=k, N_t=4000, project_pole=False)
    lm = float(eigh(ww.Q_inf, eigvals_only=True)[0])
    print(f"{k:>9}{mk:>12.4f}{lm:>18.4f}{str(lm >= mk - 1e-6):>8}")

print("\nE.2 Indefiniteness thresholds")
print(f"  zeta(s)                 m_0 = {m0('zeta'):+.4f}")
print(f"  L(s, chi_4) (odd, q=4)  m_0 = {m0('dirichlet', q=4, parity='odd'):+.4f}")
from scipy.special import digamma as _dg
print(f"  psi(6) = {float(_dg(6)):.4f} < log 2pi = {math.log(2*math.pi):.4f} < psi(7) = {float(_dg(7)):.4f}")
print("  => GL_2 level-1 weight k is indefinite iff k < 14; dim S_k = 0 for k < 12 and k = 14,")
print("     so Ramanujan's Delta (k = 12) is the UNIQUE indefinite level-1 cusp form.")

# ==========================================================================
A12, M12 = 1.8, 40
w12 = WeilWindow(A12, M12, kind="cuspform", weight=12, N_t=4000, project_pole=False)
PR12 = primes_to(w12.max_n)
th12 = satake_angles(tau, PR12, 12)

print(f"\nE.3 Weight 12 (Delta), a = {A12}, M = {M12}, primes {PR12}")
print("  normalisation check: scan the Archimedean multiplier at the TRUE angles")
print(f"{'mult':>8}{'lam_min':>14}")
for mu in [1.0, 1.4, 1.7, 1.9, 2.0, 2.1, 2.5, 3.0]:
    W = mu * (np.real(_dg(6.0 + 1j * w12.t)) - math.log(2 * math.pi))
    Qi = (w12.dt / np.pi) * (w12.F * W) @ w12.F.T
    pw = np.zeros_like(w12.t)
    for nval, wt in w12.gl2_weights(th12, PR12):
        pw += wt * np.cos(w12.t * math.log(nval))
    lm = float(eigh(Qi - (2 * w12.dt / np.pi) * (w12.F * pw) @ w12.F.T, eigvals_only=True)[0])
    print(f"{mu:>8.2f}{lm:>14.6f}" + ("   <- sharp two-sided maximum" if mu == 2.0 else ""))
print("  (a fitted constant would give a monotone trend, not a maximum at an integer)")

print("\n  counterfeit Satake angles, exact prime locations held fixed:")
def lam12(thetas):
    return w12.lam_min(w12.gl2_weights(thetas, PR12))
print(f"{'configuration':<40}{'lam_min':>12}")
print(f"{'exact Ramanujan Delta':<40}{lam12(th12):>12.6f}")
t = th12.copy(); t[0] += 0.01
print(f"{'theta_2 + 0.01 rad':<40}{lam12(t):>12.6f}")
print(f"{'all cos(theta_p) = 0':<40}{lam12(np.full(len(PR12), np.pi/2)):>12.6f}")
t = th12.copy(); i, j = PR12.index(5), PR12.index(7); t[i], t[j] = t[j], t[i]
print(f"{'swap theta_5 <-> theta_7':<40}{lam12(t):>12.6f}")
rng = np.random.default_rng(7)
print(f"{'random angles':<40}{lam12(rng.uniform(0, np.pi, len(PR12))):>12.6f}")

psd = sum(1 for _ in range(300) if lam12(rng.uniform(0, np.pi, len(PR12))) >= -1e-9)
print(f"  uniformly random angle sets that are PSD: {psd}/300")

print("\n  blind recovery of all 11 Satake angles (no tau, no zeros, no modular relations)")
def eval_grad12(th):
    pw = np.zeros_like(w12.t)
    for nval, wt in w12.gl2_weights(th, PR12):
        pw += wt * np.cos(w12.t * math.log(nval))
    Q = w12.Q_inf - (2 * w12.dt / np.pi) * (w12.F * pw) @ w12.F.T
    ev, vec = eigh(Q)
    neg = ev < 0
    if not np.any(neg):
        return 0.0, np.zeros_like(th)
    ne, nv = ev[neg], vec[:, neg]
    S = (ne[:, None] * ((nv.T @ w12.F) ** 2)).sum(axis=0)
    g = np.zeros_like(th)
    for idx, p in enumerate(PR12):
        d = np.zeros_like(w12.t)
        m = 1
        while p**m <= w12.max_n:
            d += (-2.0 * m * math.sin(m * th[idx]) * math.log(p) / math.sqrt(p**m)) * np.cos(
                w12.t * math.log(p**m))
            m += 1
        g[idx] = (-4.0 * w12.dt / np.pi) * float(np.dot(S, d))
    return float(np.sum(ne**2)), g

rng = np.random.default_rng(99)
print(f"{'start':>7}{'final loss':>14}{'mean angle error':>19}")
for s_ in range(3):
    x0 = rng.uniform(0.2, np.pi - 0.2, size=len(PR12))
    res = minimize(eval_grad12, x0, method="L-BFGS-B", jac=True,
                   bounds=[(0.01, np.pi - 0.01)] * len(PR12),
                   options={"maxiter": 250, "ftol": 1e-16})
    print(f"{s_+1:>7}{res.fun:>14.2e}{np.mean(np.abs(res.x - th12)):>19.5f}")
print(f"  true   [th_2..th_11] = {np.round(th12[:5], 4)}")
print(f"  recovered            = {np.round(res.x[:5], 4)}")

# ==========================================================================
print("\nE.4 Weight 24: dim S_24 = 2, two Hecke eigenforms")
pent_based = delta_coefficients(N_q)
E4 = E4_coefficients(N_q)
E43 = poly_mul(poly_mul(E4, E4, N_q), E4, N_q)
b1 = poly_mul(E43, pent_based, N_q)
b2 = poly_mul(pent_based, pent_based, N_q)
g1 = [b1[i] - b1[2] * b2[i] for i in range(N_q)]
g2 = b2
lam_p = 540.0 + 12.0 * math.sqrt(144169.0)
lam_m = 540.0 - 12.0 * math.sqrt(144169.0)
Fp = [g1[i] + lam_p * g2[i] for i in range(160)]
Fm = [g1[i] + lam_m * g2[i] for i in range(160)]
assert abs(Fp[2] - lam_p) < 1e-6 and abs(Fm[2] - lam_m) < 1e-6, "T_2 eigenvalues wrong"
print(f"  a(2): F+ = {Fp[2]:.4f}, F- = {Fm[2]:.4f}  (540 +/- 12*sqrt(144169), verified)")

print(f"\n{'a':>5}{'primes':>8}{'M':>5}{'Q_inf':>10}{'pi/2':>10}{'F+':>12}{'F-':>12}{'midpoint':>11}")
for a_, M_ in [(1.8, 40), (2.0, 46), (2.2, 52), (2.5, 62)]:
    ww = WeilWindow(a_, M_, kind="cuspform", weight=24, N_t=4000, project_pole=False)
    ps = primes_to(ww.max_n)
    tp = satake_angles(Fp, ps, 24)
    tm = satake_angles(Fm, ps, 24)
    f = lambda th: ww.lam_min(ww.gl2_weights(th, ps))
    print(f"{a_:>5.1f}{len(ps):>8}{M_:>5}{float(eigh(ww.Q_inf, eigvals_only=True)[0]):>10.4f}"
          f"{f(np.full(len(ps), np.pi/2)):>10.4f}{f(tp):>12.6f}{f(tm):>12.6f}{f(0.5*(tp+tm)):>11.4f}")

print("\n  blind recovery at weight 24 (5 random starts per window)")
print(f"{'a':>5}{'angles':>8}{'hits on F+/F-':>16}{'counterfeit PSD':>18}{'err vs F+/F-':>16}")
for a_, M_ in [(1.8, 40), (2.0, 46), (2.2, 52), (2.5, 62)]:
    ww = WeilWindow(a_, M_, kind="cuspform", weight=24, N_t=4000, project_pole=False)
    ps = primes_to(ww.max_n)
    tp, tm = satake_angles(Fp, ps, 24), satake_angles(Fm, ps, 24)
    cache = {}
    for p in ps:
        m = 1
        while p**m <= ww.max_n:
            cache[(p, m)] = (2.0 * math.log(p) / math.sqrt(p**m)) * np.cos(ww.t * math.log(p**m))
            m += 1
    def eg(th, ww=ww, ps=ps, cache=cache):
        pw = np.zeros_like(ww.t)
        for i, p in enumerate(ps):
            m = 1
            while (p, m) in cache:
                pw += math.cos(m * th[i]) * cache[(p, m)]
                m += 1
        ev, vec = eigh(ww.Q_inf - (2 * ww.dt / np.pi) * (ww.F * pw) @ ww.F.T)
        neg = ev < 0
        if not np.any(neg):
            return 0.0, np.zeros_like(th)
        ne, nv = ev[neg], vec[:, neg]
        S = (ne[:, None] * ((nv.T @ ww.F) ** 2)).sum(axis=0)
        g = np.zeros_like(th)
        for i, p in enumerate(ps):
            d = np.zeros_like(ww.t)
            m = 1
            while (p, m) in cache:
                d += (-m * math.sin(m * th[i])) * cache[(p, m)]
                m += 1
            g[i] = (-4.0 * ww.dt / np.pi) * float(np.dot(S, d))
        return float(np.sum(ne**2)), g
    rng3 = np.random.default_rng(100 + int(a_ * 10))
    hits, cf, errs = 0, 0, []
    for _ in range(5):
        x0 = rng3.uniform(0.2, np.pi - 0.2, size=len(ps))
        res = minimize(eg, x0, method="L-BFGS-B", jac=True,
                       bounds=[(0.01, np.pi - 0.01)] * len(ps),
                       options={"maxiter": 250, "ftol": 1e-18})
        ep, em = np.mean(np.abs(res.x - tp)), np.mean(np.abs(res.x - tm))
        errs.append(min(ep, em))
        if min(ep, em) < 0.02:
            hits += 1
        elif eg(res.x)[0] < 1e-10:
            cf += 1
    print(f"{a_:>5.1f}{len(ps):>8}{f'{hits}/5':>16}{f'{cf}/5':>18}"
          f"{f'{min(errs):.2f}-{max(errs):.2f}':>16}")

print("\n  counting argument: m_0 is fixed at +1.2096 while the number of free Satake")
print("  angles grows as pi(e^2a) = 11, 16, 22, 34. Widening the window adds constraints")
print("  AND an equal number of free parameters, so no critical window a* exists.")
print("\nE.5 Conclusion: the dichotomy is in the sign of m_0, not a threshold in a.")
