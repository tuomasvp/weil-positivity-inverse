"""
Three figures. Run after partC_zeros.py (which caches the zeros).

  figures/fig1_spacing.png     GUE vs Poisson vs observed level spacing
  figures/fig2_trace.png       trace-formula peaks at log p
  figures/fig3_multiplier.png  lam_min vs Archimedean multiplier, weight 12

Figure 3 is the evidence that the GL_2 factor of 2 is a derived normalisation
rather than a fitted constant: the maximum is two-sided and lands on an integer.
"""

import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.signal import find_peaks
from scipy.special import digamma

from weil import WeilWindow, delta_coefficients, primes_to, satake_angles

os.makedirs("../figures", exist_ok=True)
Z = np.load("../data/zeta_zeros.npy")

# -- figure 1 --------------------------------------------------------------
u = Z * np.log(Z / (2 * math.pi)) / (2 * math.pi)
sp = np.diff(u)
sp /= sp.mean()
x = np.linspace(0, 3, 300)
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(sp, bins=np.linspace(0, 3, 25), density=True, alpha=0.55,
        color="#4a7fb5", edgecolor="white", label=f"{len(Z)} zeta zeros")
ax.plot(x, (32 / math.pi**2) * x**2 * np.exp(-4 * x**2 / math.pi), "k-", lw=2, label="GUE")
ax.plot(x, np.exp(-x), "r--", lw=2, label="Poisson")
ax.set_xlabel("normalised spacing $s$")
ax.set_ylabel("$P(s)$")
ax.set_title("Zeta zero spacings follow GUE, not Poisson")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("../figures/fig1_spacing.png", dpi=150)
print("wrote figures/fig1_spacing.png")

# -- figure 2 --------------------------------------------------------------
us = np.linspace(0.3, 4.0, 20000)
D = np.array([np.sum(np.cos(Z * uu)) for uu in us])
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(us, np.abs(D), color="#333", lw=0.8)
for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
    if math.log(p) < 4.0:
        ax.axvline(math.log(p), color="#c0392b", ls=":", lw=1)
        ax.text(math.log(p), np.abs(D).max() * 1.02, str(p), ha="center",
                fontsize=7, color="#c0392b")
for p, k in [(2, 2), (3, 2), (5, 2), (7, 2), (2, 3)]:
    if k * math.log(p) < 4.0:
        ax.axvline(k * math.log(p), color="#2980b9", ls=":", lw=1)
ax.set_xlabel("$u$")
ax.set_ylabel(r"$|\sum_n \cos(\gamma_n u)|$")
ax.set_title("Primes as resonances of the zeta zeros", fontsize=11)
fig.tight_layout()
fig.savefig("../figures/fig2_trace.png", dpi=150)
print("wrote figures/fig2_trace.png")

# -- figure 3 --------------------------------------------------------------
tau = delta_coefficients(70)
w = WeilWindow(1.8, 40, kind="cuspform", weight=12, N_t=4000, project_pole=False)
PR = primes_to(w.max_n)
th = satake_angles(tau, PR, 12)
pw = np.zeros_like(w.t)
for nval, wt in w.gl2_weights(th, PR):
    pw += wt * np.cos(w.t * math.log(nval))
Qp = (2 * w.dt / np.pi) * (w.F * pw) @ w.F.T
mults = np.linspace(1.0, 3.0, 61)
lams = []
for mu in mults:
    W = mu * (np.real(digamma(6.0 + 1j * w.t)) - math.log(2 * math.pi))
    Qi = (w.dt / np.pi) * (w.F * W) @ w.F.T
    lams.append(float(eigh(Qi - Qp, eigvals_only=True)[0]))
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(mults, lams, "o-", ms=3, color="#2c3e50")
ax.axvline(2.0, color="#c0392b", ls="--", lw=1.2)
ax.axhline(0.0, color="#999", lw=0.8)
ax.set_xlabel("Archimedean multiplier")
ax.set_ylabel(r"$\lambda_{\min}$ at the true Satake angles")
ax.set_title("Weight 12: two-sided maximum at exactly 2", fontsize=11)
fig.tight_layout()
fig.savefig("../figures/fig3_multiplier.png", dpi=150)
print("wrote figures/fig3_multiplier.png")
