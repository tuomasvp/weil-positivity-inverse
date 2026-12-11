"""
Shared machinery for the semilocal Weil quadratic form.

Every script in this repository imports from here. In particular the GL_2
Archimedean multiplier lives in exactly one place (see `archimedean_symbol`),
because getting it wrong is the single easiest way to produce a convincing
but false result.
"""

import math

import numpy as np
from scipy.linalg import eigh
from scipy.special import digamma

# --------------------------------------------------------------------------
# Paley-Wiener basis on L^2_even([-a, a])
# --------------------------------------------------------------------------


def F_basis(t, M, a):
    """Fourier transforms of the first M even basis functions supported in [-a, a].

    Returns an array of shape (M,) + t.shape.
    """
    t = np.asarray(t, dtype=float)
    out = np.zeros((M,) + t.shape)
    out[0] = np.sqrt(2 * a) * np.sinc(t * a / np.pi)
    for k in range(1, M):
        w = k * np.pi / a
        diff = t - w
        term1 = np.where(
            np.abs(diff) < 1e-10, a, np.sin(diff * a) / np.where(np.abs(diff) < 1e-10, 1.0, diff)
        )
        summ = t + w
        term2 = np.where(
            np.abs(summ) < 1e-10, a, np.sin(summ * a) / np.where(np.abs(summ) < 1e-10, 1.0, summ)
        )
        out[k] = (term1 + term2) / np.sqrt(a)
    return out


def build_pole_projector(M, a):
    """Projector onto the complement of the pole vector.

    Only zeta(s) has a pole, so this is used for GL_1 zeta and NOT for
    L(s, chi) with chi non-trivial, nor for cusp forms.
    """
    c = np.zeros(M)
    c[0] = (1 / np.sqrt(2 * a)) * 4 * np.sinh(a / 2)
    for k in range(1, M):
        w = k * np.pi / a
        c[k] = (2 * (0.5 * np.sinh(a / 2) * ((-1) ** k)) / (0.25 + w**2)) / np.sqrt(a)
    c /= np.linalg.norm(c)
    U, _, _ = np.linalg.svd(c[:, None], full_matrices=True)
    return U[:, 1:]


# --------------------------------------------------------------------------
# Quadrature
# --------------------------------------------------------------------------
#
# PITFALL (documented in README section 8): the integrand oscillates at
# frequencies up to log(e^{2a}) = 2a. Accuracy is controlled by the STEP SIZE
# dt, not by the cutoff T. Scaling T and N_t together leaves dt unchanged and
# tests only the tail. Use dt <= 0.021 for a <= 2.5; coarser grids make
# lambda_min spuriously negative by ~2e-3.


def midpoint_grid(T_cut=250.0, N_t=12000):
    dt = T_cut / N_t
    return (np.arange(N_t) + 0.5) * dt, dt


# --------------------------------------------------------------------------
# Archimedean symbols
# --------------------------------------------------------------------------


def archimedean_symbol(t, kind, **kw):
    """Fourier symbol W_infty(t) of the Archimedean term.

    kind='zeta'        : Re psi(1/4 + i t/2) - log(pi)
    kind='dirichlet'   : even/odd character mod q (pass q=, parity='even'|'odd')
    kind='cuspform'    : level-1 holomorphic cusp form of weight k (pass weight=)

    The factor 2 in the cuspform case is NOT a fitted constant. It comes from
    the degree-2 Gamma_C(s + (k-1)/2) factor. partE_gl2.py scans the multiplier
    and finds a sharp two-sided maximum of lambda_min at exactly 2.000, which
    is the empirical confirmation.
    """
    if kind == "zeta":
        return np.real(digamma(0.25 + 0.5j * t)) - np.log(np.pi)
    if kind == "dirichlet":
        q = kw["q"]
        sigma = 0.25 if kw.get("parity", "even") == "even" else 0.75
        return np.real(digamma(sigma + 0.5j * t)) - np.log(np.pi / q)
    if kind == "cuspform":
        k = kw["weight"]
        return 2.0 * (np.real(digamma(k / 2.0 + 1j * t)) - np.log(2.0 * np.pi))
    raise ValueError(f"unknown kind: {kind}")


def m0(kind, **kw):
    """Archimedean minimum W_infty(0).

    Re psi(sigma + i t) is increasing in |t| for sigma > 0, so the infimum of
    the symbol is at t = 0. Proposition (README E.1): lambda_min(Q_inf) >= m0.
    """
    return float(archimedean_symbol(np.array([0.0]), kind, **kw)[0])


# --------------------------------------------------------------------------
# Prime side
# --------------------------------------------------------------------------


def primes_to(x):
    out = []
    for n in range(2, int(x) + 1):
        if all(n % p for p in out):
            out.append(n)
    return out


def prime_powers_to(x):
    """[(p, m, p**m)] for all prime powers <= x."""
    out = []
    for p in primes_to(x):
        m = 1
        while p**m <= x:
            out.append((p, m, p**m))
            m += 1
    return out


# --------------------------------------------------------------------------
# The quadratic form
# --------------------------------------------------------------------------


class WeilWindow:
    """Semilocal Weil quadratic form Q_a = Q_infty - Q_prime on [-a, a].

    kind / kw are passed through to archimedean_symbol.
    project_pole should be True only for zeta(s).
    """

    def __init__(self, a, M, kind="zeta", T_cut=250.0, N_t=12000, project_pole=True, **kw):
        self.a, self.M, self.kind, self.kw = a, M, kind, kw
        self.t, self.dt = midpoint_grid(T_cut, N_t)
        self.max_n = math.exp(2 * a)
        W = archimedean_symbol(self.t, kind, **kw)
        F = F_basis(self.t, M, a)
        self.P = build_pole_projector(M, a) if project_pole else np.eye(M)
        self.F = self.P.T @ F
        self.Q_inf = (self.dt / np.pi) * (self.F * W) @ self.F.T

    # -- weight helpers ----------------------------------------------------

    def gl1_weights(self, primes=None, chi=None):
        """[(p^m, Lambda-weight)] for a GL_1 Euler product."""
        primes = primes_to(self.max_n) if primes is None else primes
        out = []
        for p in primes:
            m = 1
            while p**m <= self.max_n:
                w = math.log(p) / math.sqrt(p**m)
                if chi is not None:
                    w *= chi(p**m)
                if w != 0.0:
                    out.append((p**m, w))
                m += 1
        return out

    def gl2_weights(self, thetas, primes=None):
        """[(p^m, weight)] for a GL_2 Euler product with Satake angles theta_p.

        Coefficient is 2 cos(m theta_p) log p / p^{m/2}.
        """
        primes = primes_to(self.max_n) if primes is None else primes
        out = []
        for p, th in zip(primes, thetas):
            m = 1
            while p**m <= self.max_n:
                out.append((p**m, 2.0 * math.cos(m * th) * math.log(p) / math.sqrt(p**m)))
                m += 1
        return out

    # -- assembly ----------------------------------------------------------

    def Q(self, weights):
        pw = np.zeros_like(self.t)
        for n, w in weights:
            if w != 0.0:
                pw += w * np.cos(self.t * math.log(n))
        return self.Q_inf - (2.0 * self.dt / np.pi) * (self.F * pw) @ self.F.T

    def lam_min(self, weights):
        return float(eigh(self.Q(weights), eigvals_only=True)[0])

    def tach_energy(self, weights):
        """Sum of squares of negative eigenvalues. Zero iff Q_a is PSD."""
        e = eigh(self.Q(weights), eigvals_only=True)
        neg = e[e < 0.0]
        return float(np.sum(neg**2))

    def ground_state_zeros(self, weights, t_lo, t_hi, n_scan=14000):
        """Roots of the ground-state eigenvector's Fourier transform."""
        _, vecs = eigh(self.Q(weights))
        v0 = self.P @ vecs[:, 0]
        ts = np.linspace(t_lo, t_hi, n_scan)
        Fv = v0 @ F_basis(ts, self.M, self.a)
        z = [
            ts[i] - Fv[i] * (ts[i + 1] - ts[i]) / (Fv[i + 1] - Fv[i])
            for i in range(len(ts) - 1)
            if Fv[i] * Fv[i + 1] < 0
        ]
        return np.array(z), v0


# --------------------------------------------------------------------------
# Information-theoretic separation measure (Parts A and B)
# --------------------------------------------------------------------------


def binary_entropy(p):
    p = float(np.clip(p, 1e-12, 1 - 1e-12))
    return -(p * math.log2(p) + (1 - p) * math.log2(1 - p))


def mutual_information(f, y, bins=50):
    """Bits of I(f; y) for binary y, by quantile binning of f.

    Indifferent to how the information is encoded, so a null result rules out
    nonlinear and interaction effects as well as linear ones.
    """
    f = np.asarray(f, dtype=float)
    q = np.unique(np.quantile(f, np.linspace(0, 1, bins + 1)))
    b = np.digitize(f, q[1:-1])
    base = y.mean()
    H = 0.0
    for k in np.unique(b):
        mask = b == k
        H += mask.mean() * binary_entropy(y[mask].mean())
    return binary_entropy(base) - H


def conditional_information(state, y):
    """I(state; y) for a discrete state vector."""
    base = y.mean()
    H = 0.0
    for k in np.unique(state):
        mask = state == k
        H += mask.mean() * binary_entropy(y[mask].mean())
    return binary_entropy(base) - H


def sieve(N):
    s = np.ones(N, bool)
    s[:2] = False
    for i in range(2, int(N**0.5) + 1):
        if s[i]:
            s[i * i :: i] = False
    return s


# --------------------------------------------------------------------------
# Modular forms (Part E)
# --------------------------------------------------------------------------


def eta_power_series(N_q):
    """Coefficients of prod_{m>=1} (1 - q^m) via the pentagonal number theorem."""
    pent = [0] * N_q
    k = 0
    while True:
        e1, e2 = k * (3 * k - 1) // 2, k * (3 * k + 1) // 2
        if e1 >= N_q and e2 >= N_q:
            break
        sign = -1 if k % 2 else 1
        if e1 < N_q:
            pent[e1] = sign
        if k > 0 and e2 < N_q:
            pent[e2] = sign
        k += 1
    return pent


def poly_mul(a, b, limit):
    r = [0] * limit
    for i in range(limit):
        if a[i] == 0:
            continue
        for j in range(limit - i):
            r[i + j] += a[i] * b[j]
    return r


def delta_coefficients(N_q):
    """Ramanujan tau(n) for n < N_q, as a list indexed by n (index 0 unused)."""
    p = eta_power_series(N_q)
    for _ in range(4):  # (1-q^m)^24 by repeated squaring: 2,4,8,16 then *8
        p = poly_mul(p, p, N_q)
    p = poly_mul(p, eta_power_series_pow8(N_q), N_q)
    return [0] + p[:-1]


def eta_power_series_pow8(N_q):
    p = eta_power_series(N_q)
    for _ in range(3):
        p = poly_mul(p, p, N_q)
    return p


def E4_coefficients(N_q):
    E4 = [0] * N_q
    E4[0] = 1
    for n in range(1, N_q):
        E4[n] = 240 * sum(d**3 for d in range(1, n + 1) if n % d == 0)
    return E4


def satake_angles(coeffs, primes, weight):
    """theta_p from a(p) = 2 p^{(k-1)/2} cos(theta_p)."""
    e = (weight - 1) / 2.0
    return np.array([math.acos(float(np.clip(coeffs[p] / (2.0 * p**e), -1, 1))) for p in primes])
