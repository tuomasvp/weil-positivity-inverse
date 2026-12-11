"""
Part C - the rigid structure is in the zeros, and the primes are its resonances.

Reproduces README section 4. Runtime ~4 min (mostly zetazero).
Caches zeros to data/zeta_zeros.npy.
"""

import math
import os

import numpy as np
from scipy.signal import find_peaks

from weil import sieve

SEED = 0
os.makedirs("../data", exist_ok=True)
CACHE = "../data/zeta_zeros.npy"

if os.path.exists(CACHE):
    Z = np.load(CACHE)
else:
    from mpmath import mp, zetazero
    mp.dps = 15
    Z = np.array([float(zetazero(k).imag) for k in range(1, 1001)])
    np.save(CACHE, Z)
assert abs(Z[0] - 14.134725) < 1e-5, "first zeta zero wrong"
print(f"Part C - {len(Z)} zeta zeros, gamma_1 = {Z[0]:.6f}\n")

u = Z * np.log(Z / (2 * math.pi)) / (2 * math.pi)   # unfold to unit mean spacing
sp = np.diff(u)
sp = sp / sp.mean()

print("C.1 Spacing distribution: GUE vs Poisson")
bins = np.linspace(0, 3, 16)
obs, _ = np.histogram(sp, bins=bins, density=True)
mid = (bins[:-1] + bins[1:]) / 2
gue = (32 / math.pi**2) * mid**2 * np.exp(-4 * mid**2 / math.pi)
poi = np.exp(-mid)
print(f"{'s':>6}{'observed':>11}{'GUE':>10}{'Poisson':>10}")
for m_, o, g_, p_ in list(zip(mid, obs, gue, poi))[:8]:
    print(f"{m_:>6.2f}{o:>11.4f}{g_:>10.4f}{p_:>10.4f}")
print(f"  SSE vs GUE     = {np.sum((obs-gue)**2):.4f}")
print(f"  SSE vs Poisson = {np.sum((obs-poi)**2):.4f}")
print(f"  smallest spacing {sp.min():.4f}; near-collisions (<0.1): {100*np.mean(sp<0.1):.2f}%")
print(f"  spacing variance {sp.var():.4f}   (GUE 0.178, Poisson 1.000)")

print("\nC.2 Poisson control through the same pipeline")
rng = np.random.default_rng(SEED)
fake = np.sort(rng.uniform(u.min(), u.max(), len(u)))
fs = np.diff(fake)
fs = fs / fs.mean()
print(f"  control: variance {fs.var():.4f}, min spacing {fs.min():.5f}, "
      f"near-collisions {100*np.mean(fs<0.1):.2f}%")

print("\nC.3 Rigidity does not fade with height")
for lab, sl in [("zeros 1-333", slice(0, 333)), ("zeros 334-666", slice(333, 666)),
                ("zeros 667-1000", slice(666, 1000))]:
    a = np.diff(u[sl])
    a = a / a.mean()
    print(f"  {lab:<16} variance {a.var():.4f}   near-collisions {100*np.mean(a<0.1):.2f}%")

print("\nC.4 The primes' irregularity IS the zeros (explicit formula)")
M = 20_001
s = sieve(M)
lp = np.zeros(M)
for p in np.flatnonzero(s):
    q = int(p)
    while q < M:
        lp[q] = math.log(p)
        q *= int(p)
cum = np.cumsum(lp)
xs = np.arange(100, 20_000, 7.0)
err = cum[xs.astype(int)] - xs

def zero_sum(x, K):
    L, r = np.log(x), np.sqrt(x)
    out = np.zeros_like(x)
    for g in Z[:K]:
        out += 2 * r * (0.5 * np.cos(g * L) + g * np.sin(g * L)) / (0.25 + g * g)
    return -out

print(f"{'zeros':>8}{'correlation':>14}{'variance explained':>21}")
for K in [1, 5, 20, 100, 300, 1000]:
    c = np.corrcoef(err, zero_sum(xs, K))[0, 1]
    print(f"{K:>8}{c:>14.4f}{100*c*c:>20.1f}%")

print("\nC.5 Primes as periodic-orbit periods (blind peak search, NO prime input)")
us = np.linspace(0.3, 4.0, 40_000)
D = np.array([np.sum(np.cos(Z * uu)) for uu in us])
pk, _ = find_peaks(np.abs(D), height=np.abs(D).std() * 4)
exp = sorted((k * math.log(p), p, k)
             for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
             for k in (1, 2, 3) if 0.3 < k * math.log(p) < 4.0)
print(f"{'peak u':>12}{'height':>10}{'log p^k':>12}{'p':>5}{'k':>3}{'error':>10}")
matched = 0
for uu, h in sorted(zip(us[pk], np.abs(D)[pk]))[:20]:
    e, p, k = min(exp, key=lambda z: abs(z[0] - uu))
    if abs(e - uu) < 0.01:
        matched += 1
    print(f"{uu:>12.5f}{h:>10.1f}{e:>12.5f}{p:>5}{k:>3}{abs(e-uu):>10.5f}")
print(f"  matched to a prime-power logarithm: {matched}/{len(us[pk][:20])}")
print("\n  amplitude law, observed / (log p * p^-k/2):")
for uu, h in sorted(zip(us[pk], np.abs(D)[pk]))[:10]:
    e, p, k = min(exp, key=lambda z: abs(z[0] - uu))
    if abs(e - uu) < 0.01:
        print(f"    p={p:<3} k={k}  ratio {h/(math.log(p)/p**(k/2)):.1f}")
