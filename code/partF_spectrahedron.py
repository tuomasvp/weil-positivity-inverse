"""
Part F - the convex Weil spectrahedron on the integer lattice.

Reproduces README section 7. Runtime ~6 min.

The idea: instead of moving continuous prime POSITIONS p_k (which varies the
frequencies cos(t log p_k) and produces an oscillatory, trap-filled landscape),
fix the frequency lattice to ALL integers n = 2..N and treat the arithmetic
WEIGHTS c_n >= 0 as the variables:

    Q_a(c) = Q_inf,a - sum_{n=2}^{N} c_n Q_{n,a}  >=  0,   c_n >= 0

Q_a(c) is LINEAR in c, so the feasible set is a convex spectrahedron and the
search has no local traps. The question is whether the von Mangoldt weights
Lambda(n)/sqrt(n) are singled out by the geometry.

RESULT: partly. Generic positive objectives land within ~1e-3 of von Mangoldt,
with composites driven to <= 0.002, from a flat start with no divisibility
input. But the feasible set has genuine residual volume: an objective that
deliberately rewards composite weight finds feasible points with composite mass
up to 0.15, and that slack does NOT shrink with basis size. So von Mangoldt is
not a vertex, and "maximal l_1 extreme point" would be too strong a claim.
"""

import math

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize

from weil import F_basis, archimedean_symbol, build_pole_projector, midpoint_grid

SEED = 2026
N_INT = 24
LADDER = [4.5, 6.5, 8.5, 10.5, 13.5, 16.5, 20.5, 24.5]


def von_mangoldt(N):
    """c_n = Lambda(n)/sqrt(n) for n = 2..N."""
    c = np.zeros(N - 1)
    for n in range(2, N + 1):
        t, p_found = n, None
        for p in range(2, n + 1):
            if t % p == 0:
                p_found = p
                while t % p == 0:
                    t //= p
                break
        if t == 1 and p_found is not None:
            c[n - 2] = math.log(p_found) / math.sqrt(n)
    return c


def build_windows(ladder, m_scale=18, N_t=3000):
    t, dt = midpoint_grid(250.0, N_t)
    W = archimedean_symbol(t, "zeta")
    cos_all = np.array([np.cos(t * math.log(n)) for n in range(2, N_INT + 1)])
    out = []
    for x in ladder:
        a = 0.5 * math.log(x)
        M = max(20, int(m_scale * a + 8))
        Fp = build_pole_projector(M, a).T @ F_basis(t, M, a)
        Qi = (dt / np.pi) * (Fp * W) @ Fp.T
        n_max = min(N_INT, int(math.floor(x)))
        Qs = np.array([(2.0 * dt / np.pi) * (Fp * cos_all[n - 2]) @ Fp.T
                       for n in range(2, n_max + 1)])
        out.append((n_max, Qi, Qs))
    return out


def make_objective(windows):
    """Loss = sum over windows of 0.5*sum(negative eigenvalues^2), plus reg*<w,c>.

    A NEGATIVE reg maximises <w, c> (pushes against the upper PSD boundary);
    a POSITIVE reg minimises it. The sign matters: the weights are SUBTRACTED
    from Q_inf, so minimising sum(c) shrinks away from von Mangoldt.
    """
    def obj(c, reg=0.0, w=None):
        w = np.ones_like(c) if w is None else w
        total = reg * float(np.dot(w, c))
        grad = reg * w.copy()
        lam_min = 1e9
        for n_max, Qi, Qs in windows:
            k = n_max - 1
            ev, vec = eigh(Qi - np.tensordot(c[:k], Qs, axes=([0], [0])))
            lam_min = min(lam_min, ev[0])
            neg = ev < 0.0
            if not np.any(neg):
                continue
            ne, nv = ev[neg], vec[:, neg]
            total += 0.5 * float(np.sum(ne**2))
            grad[:k] -= np.tensordot(Qs, (nv * ne) @ nv.T, axes=([1, 2], [0, 1]))
        return total, grad, lam_min
    return obj


def solve(obj, w, c0=None, schedule=(-1e-4, -1e-6, -1e-8)):
    """Continuation on the regularisation strength from a flat start."""
    c = np.full(N_INT - 1, 0.25) if c0 is None else c0.copy()
    for reg in schedule:
        c = minimize(lambda z: obj(z, reg, w)[:2], c, method="L-BFGS-B", jac=True,
                     bounds=[(0.0, 5.0)] * (N_INT - 1),
                     options={"maxiter": 1200, "ftol": 1e-24, "gtol": 1e-14}).x
    return c


c_true = von_mangoldt(N_INT)
COMPOSITES = [n - 2 for n in range(2, 21) if c_true[n - 2] == 0.0]


def score(c):
    return (np.mean(np.abs(c[:19] - c_true[:19])), np.max(c[COMPOSITES]))


# ==========================================================================
windows = build_windows(LADDER)
obj = make_objective(windows)
print(f"Part F - convex Weil spectrahedron, integers n = 2..{N_INT}, "
      f"{len(LADDER)} windows e^2a = {LADDER}\n")
print(f"F.0 at the true von Mangoldt weights: min lam_min = {obj(c_true)[2]:+.8f}, "
      f"loss = {obj(c_true)[0]:.2e}")

print("\nF.1 Objective sign: the weights are SUBTRACTED, so l_1 must be MAXIMISED")
print(f"{'objective':<34}{'min lam_min':>14}{'MAE(2..20)':>13}{'MaxComp':>10}")
for label, sched in [("pure feasibility (reg = 0)", (0.0, 0.0, 0.0)),
                     ("l_1 MIN (reg = +1e-5)", (1e-5, 1e-5, 1e-5)),
                     ("l_1 MAX (reg = -1e-4 -> -1e-8)", (-1e-4, -1e-6, -1e-8))]:
    c = solve(obj, np.ones(N_INT - 1), schedule=sched)
    mae, mc = score(c)
    print(f"{label:<34}{obj(c)[2]:>14.8f}{mae:>13.5f}{mc:>10.5f}")

print("\nF.2 Recovery table, l_1-max from a flat start c_n = 0.25")
print("    (no divisibility rules, no factoring, no zeta zeros)")
c_best = solve(obj, np.ones(N_INT - 1))
print(f"{'n':>3}{'true Lambda(n)/sqrt n':>24}{'recovered':>12}{'error':>10}   class")
for n in range(2, 21):
    cls = "prime" if c_true[n - 2] > 0 and all(n % p for p in range(2, n)) else (
        "prime power" if c_true[n - 2] > 0 else "COMPOSITE")
    print(f"{n:>3}{c_true[n-2]:>24.6f}{c_best[n-2]:>12.6f}"
          f"{abs(c_best[n-2]-c_true[n-2]):>10.6f}   {cls}")

# ==========================================================================
print("\nF.3 Is von Mangoldt a VERTEX? Maximise other positive functionals.")
print("    A vertex is the unique maximiser of EVERY positive objective.")
rng = np.random.default_rng(SEED)
adversarial = np.ones(N_INT - 1)
for n in [6, 10, 14, 15, 18]:
    adversarial[n - 2] = 3.0
print(f"{'objective weights':<40}{'MAE(2..20)':>13}{'MaxComp':>10}{'min lam':>11}")
tests = [("uniform (the original)", np.ones(N_INT - 1))]
tests += [(f"random positive #{i+1}", rng.uniform(0.5, 1.5, N_INT - 1)) for i in range(2)]
tests += [("random positive, wide range", rng.uniform(0.2, 3.0, N_INT - 1)),
          ("ADVERSARIAL: 3x on composites", adversarial)]
for label, w in tests:
    c = solve(obj, w)
    mae, mc = score(c)
    print(f"{label:<40}{mae:>13.5f}{mc:>10.5f}{obj(c)[2]:>11.6f}")
print("  -> generic objectives land near von Mangoldt; the adversarial one does not.")
print("     All five are feasible (lam_min = 0), so the slack is real.")

# ==========================================================================
print("\nF.4 Is the slack numerical? Refine the basis and add windows.")
print(f"{'M scale':>9}{'uniform MAE':>14}{'adversarial MAE':>18}{'adv MaxComp':>14}")
for ms in [12, 18, 26, 34]:
    o = make_objective(build_windows(LADDER, m_scale=ms))
    mu, _ = score(solve(o, np.ones(N_INT - 1)))
    ma, mc = score(solve(o, adversarial))
    print(f"{ms:>9}{mu:>14.5f}{ma:>18.5f}{mc:>14.5f}")
print("  -> adversarial slack does NOT shrink with M (it grows slightly).")
print("     A finite-basis artifact would shrink. The residual volume is genuine.")

print(f"\n{'windows':>9}{'uniform MAE':>14}{'adversarial MAE':>18}{'adv MaxComp':>14}")
for nl, lad in [(4, [6.5, 10.5, 16.5, 24.5]), (8, LADDER),
                (16, [4.5, 5.5, 6.5, 8.5, 10.5, 12.5, 13.5, 14.5,
                      16.5, 18.5, 20.5, 21.5, 22.5, 23.5, 24.5, 24.9])]:
    o = make_objective(build_windows(lad))
    mu, _ = score(solve(o, np.ones(N_INT - 1)))
    ma, mc = score(solve(o, adversarial))
    print(f"{nl:>9}{mu:>14.5f}{ma:>18.5f}{mc:>14.5f}")
print("  -> more windows help modestly but show no sign of collapsing to a point.")

print("\nF.5 Conclusion")
print("  The spectrahedron is convex and trap-free, and generic positive objectives")
print("  recover Lambda(n)/sqrt(n) to ~1e-3 with composites <= 0.002 from a flat start.")
print("  But it retains genuine volume, so von Mangoldt is NOT a vertex and the")
print("  characterisation 'maximal l_1 extreme point' is too strong.")
