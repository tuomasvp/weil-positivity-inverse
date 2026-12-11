"""
Part D - the GL_1 Weil form as a detector for the true primes.

Reproduces README section 5. Runtime ~5 min.

NOTE ON QUADRATURE (README section 8): accuracy is set by the step size dt,
not the cutoff T. N_t = 12000 over [0, 250] gives dt = 0.0208, which is
adequate for a <= 2.5. At N_t = 6000 the form is spuriously negative by ~2e-3.
"""

import math

import numpy as np
from scipy.optimize import minimize, minimize_scalar

from weil import WeilWindow, primes_to

SEED = 0
A, M, N_T = 2.5, 64, 12000
w = WeilWindow(A, M, kind="zeta", N_t=N_T, project_pole=True)
LIM = math.exp(2 * A)
PR = primes_to(LIM)
print(f"Part D - a = {A}, M = {M}, N_t = {N_T} (dt = {w.dt:.4f}), {len(PR)} primes <= {LIM:.0f}\n")

print("D.0 Quadrature pitfall: dt is what matters, not T")
print("    (endpoint grid, as in a naive linspace implementation)")
import numpy as _np
from scipy.linalg import eigh as _eigh
from weil import F_basis as _FB, build_pole_projector as _BP, archimedean_symbol as _AS
def _endpoint_lam(T, Nt):
    tg = _np.linspace(0.02, T, Nt); d = tg[1] - tg[0]
    W = _AS(tg, "zeta"); F = _FB(tg, M, A); P = _BP(M, A); Fp = P.T @ F
    Qi = (d / _np.pi) * (Fp * W) @ Fp.T
    pw = _np.zeros_like(tg)
    for pp in PR:
        m = 1
        while pp ** m <= LIM:
            pw += (math.log(pp) / math.sqrt(pp ** m)) * _np.cos(tg * math.log(pp ** m)); m += 1
    return float(_eigh(Qi - (2 * d / _np.pi) * (Fp * pw) @ Fp.T, eigvals_only=True)[0]), d
print(f"{'T':>7}{'N_t':>8}{'dt':>10}{'lam_min':>14}")
for T, Nt in [(250.0, 6000), (500.0, 12000), (1000.0, 24000)]:
    lm, d = _endpoint_lam(T, Nt)
    print(f"{T:>7.0f}{Nt:>8}{d:>10.4f}{lm:>14.8f}   <- T varies, dt CONSTANT")
for Nt in [6000, 12000, 24000]:
    lm, d = _endpoint_lam(250.0, Nt)
    print(f"{250:>7}{Nt:>8}{d:>10.4f}{lm:>14.8f}   <- dt refined")
print("  -> the residual is quadrature error, not truncation. Midpoint rule (used below)")
print("     is accurate already at dt = 0.042.")

print("\nD.1 Positivity and zero recovery with the true primes")
true_w = w.gl1_weights()
print(f"  lam_min = {w.lam_min(true_w):+.9f}")
try:
    from mpmath import mp, zetazero
    mp.dps = 15
    zeta15 = np.array([float(zetazero(k).imag) for k in range(1, 16)])
except ImportError:
    zeta15 = np.load("../data/zeta_zeros.npy")[:15]
zs, _ = w.ground_state_zeros(true_w, 1.0, 70.0)
errs = [np.min(np.abs(zs - g)) for g in zeta15]
print(f"  first 15 zeta zeros recovered: mean error {np.mean(errs):.5f}, max {np.max(errs):.5f}")

print("\nD.2 Counterfeit sweep")
print(f"{'prime set':<36}{'lam_min':>12}{'mean zero err':>16}")

def report(label, weights):
    z, _ = w.ground_state_zeros(weights, 1.0, 70.0)
    e = np.mean([np.min(np.abs(z - g)) for g in zeta15]) if len(z) else float("nan")
    print(f"{label:<36}{w.lam_min(weights):>12.6f}{e:>16.5f}")

def vonmangoldt(ps):
    out = []
    for p in ps:
        m = 1
        while p**m <= LIM:
            out.append((p**m, math.log(p) / math.sqrt(p**m)))
            m += 1
    return out

report("TRUE PRIMES", true_w)
for eps in [0.001, 0.01, 0.05]:
    report(f"Beurling: all p x (1+{eps})", vonmangoldt([p * (1 + eps) for p in PR]))
sw = list(PR)
i, j = PR.index(7), PR.index(11)
swapped = []
for k, p in enumerate(PR):
    q = PR[j] if k == i else (PR[i] if k == j else p)
    m = 1
    while p**m <= LIM:
        swapped.append((p**m, math.log(q) / math.sqrt(p**m)))
        m += 1
report("Swap weights of 7 and 11", swapped)
report("Drop all p^m, m >= 2", [(p, math.log(p) / math.sqrt(p)) for p in PR])
report("All integers, log n / sqrt n", [(k, math.log(k) / math.sqrt(k)) for k in range(2, int(LIM) + 1)])
rng = np.random.default_rng(SEED)
for t in range(3):
    rs = np.sort(rng.choice(np.arange(2, int(LIM) + 1), size=len(PR), replace=False))
    report(f"Random {len(PR)}-element set, trial {t+1}", vonmangoldt([float(q) for q in rs]))
report("Only p = 3 mod 4", vonmangoldt([p for p in PR if p % 4 == 3]))
report("Only p = 1 mod 4", vonmangoldt([p for p in PR if p % 4 == 1]))

print("\nD.3 Inverse recovery: one unknown prime per window")
print(f"{'given':<18}{'window e^2a':>13}{'recovered':>12}{'true':>7}{'2nd-best ratio':>17}")
for prev, x, br, truep in [([2.0], 4.5, (2.1, 4.2), 3.0), ([2.0, 3.0], 6.5, (3.2, 6.2), 5.0),
                           ([2.0, 3.0, 5.0], 8.5, (5.2, 8.2), 7.0),
                           ([2.0, 3.0, 5.0, 7.0], 13.0, (7.5, 12.5), 11.0)]:
    ww = WeilWindow(0.5 * math.log(x), 32, kind="zeta", N_t=6000)
    def obj(c, ww=ww, prev=prev):
        out = []
        for p in prev + [c]:
            m = 1
            while p**m <= ww.max_n * 1.2:
                out.append((p**m, math.log(p) / math.sqrt(p**m)))
                m += 1
        return ww.tach_energy(out)
    g = np.linspace(br[0], br[1], 300)
    v = np.array([obj(z) for z in g])
    i0 = int(np.argmin(v))
    r = minimize_scalar(obj, bounds=(g[max(0, i0 - 1)], g[min(299, i0 + 1)]),
                        method="bounded", options={"xatol": 1e-7})
    local = [v[k] for k in range(1, len(g) - 1) if v[k] < v[k - 1] and v[k] > v[i0] and v[k] < v[k + 1]]
    ratio = min(local) / max(r.fun, 1e-30) if local else float("inf")
    print(f"{str(prev):<18}{x:>13.1f}{r.x:>12.4f}{truep:>7.0f}{ratio:>17.1e}")

print("\nD.4 Inverse recovery: TWO unknowns, unanchored, 10 random starts")
for label, x, fixed, truepair, box in [("missing (7,11)", 13.0, [2, 3, 5], (7.0, 11.0), (5.2, 12.8)),
                                       ("missing (11,13)", 16.0, [2, 3, 5, 7], (11.0, 13.0), (7.2, 15.8))]:
    ww = WeilWindow(0.5 * math.log(x), 32, kind="zeta", N_t=6000)
    base = []
    for p in fixed:
        m = 1
        while p**m <= ww.max_n * 1.1:
            base.append((p**m, math.log(p) / math.sqrt(p**m)))
            m += 1
    def obj2(xy, ww=ww, base=base):
        out = list(base)
        for p in xy:
            if p <= 1.01:
                continue
            m = 1
            while p**m <= ww.max_n * 1.1 and m <= 10:
                out.append((p**m, math.log(p) / math.sqrt(p**m)))
                m += 1
        return ww.tach_energy(out)
    rng2 = np.random.default_rng(123)
    hits, zero_sols = 0, []
    for _ in range(10):
        x0 = np.sort(rng2.uniform(box[0], box[1], size=2))
        res = minimize(obj2, x0, method="L-BFGS-B", bounds=[box, box],
                       options={"maxiter": 300, "ftol": 1e-20})
        xy = np.sort(res.x)
        if obj2(xy) < 1e-10:          # PSD to numerical tolerance
            zero_sols.append(xy)
        if np.max(np.abs(xy - np.array(truepair))) < 0.01:
            hits += 1
    ok = all(np.max(np.abs(z - np.array(truepair))) < 0.01 for z in zero_sols)
    print(f"  {label}: {hits}/10 exact hits | {len(zero_sols)} solutions reaching PSD "
          f"| every PSD solution at the true pair: {ok}")
