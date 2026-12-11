"""
Part B - three independent bounds on separating primes by intersecting surfaces.

Reproduces README section 3. Runtime ~2 min.
"""

import math

import numpy as np

from weil import binary_entropy, conditional_information, mutual_information, sieve

N = 300_000
s = sieve(N)
n = np.arange(2, N)
y = s[n].astype(float)
H = binary_entropy(y.mean())
print(f"Part B - integers 2..{N:,}, H = {H:.3f} bits\n")

print("B.1 Equidistribution: integer vs irrational helix pitch")
print(f"{'pitches':<42}{'bits':>10}")
for label, trip, offs in [
    ("integer (2,3,5), no offset", (2, 3, 5), (0, 0, 0)),
    ("integer (2,3,5), offsets (1,2,3)", (2, 3, 5), (1, 2, 3)),
]:
    st = (((n + offs[0]) % trip[0] == 0).astype(int) * 4
          + ((n + offs[1]) % trip[1] == 0) * 2
          + ((n + offs[2]) % trip[2] == 0))
    print(f"{label:<42}{conditional_information(st, y):>10.4f}")
for label, pit in [
    ("irrational (pi, e, sqrt2)", (math.pi, math.e, math.sqrt(2))),
    ("irrational (sqrt2, sqrt3, sqrt5)", (math.sqrt(2), math.sqrt(3), math.sqrt(5))),
]:
    st = (np.floor((n / pit[0]) % 1 * 4) * 16
          + np.floor((n / pit[1]) % 1 * 4) * 4
          + np.floor((n / pit[2]) % 1 * 4)).astype(int)
    print(f"{label:<42}{conditional_information(st, y):>10.4f}")
print("  -> a spiral separates primes iff its pitch is commensurate with the integers (Weyl)")

print("\nB.2 Chinese Remainder ceiling")
pr = [p for p in range(2, 40) if all(p % d for d in range(2, int(p**0.5) + 1))]
print(f"{'helices':>8}{'resolves n mod':>18}{'bits':>10}{'% of H':>10}")
prod, st = 1, np.zeros(len(n), dtype=np.int64)
for k, p in enumerate(pr[:11], 1):
    prod *= p
    st = st * 2 + (n % p == 0)
    if k in (3, 6, 11):
        b = conditional_information(st, y)
        print(f"{k:>8}{prod:>18,}{b:>10.3f}{100*b/H:>9.0f}%")
print("  coprimality is mandatory:")
for trip in [(2, 3, 5), (4, 6, 9), (3, 9, 27)]:
    st = ((n % trip[0] == 0).astype(int) * 4 + (n % trip[1] == 0) * 2 + (n % trip[2] == 0))
    print(f"    moduli {str(trip):<12} -> {conditional_information(st, y):.4f} bits")

print("\nB.3 Conditional yield per added plane (each costs one division)")
print(f"{'j':>4}{'modulus':>9}{'marginal bits':>16}{'cumulative':>13}")
st, prev = np.zeros(len(n), dtype=np.int64), 0.0
primes_200 = [p for p in range(2, 200) if all(p % d for d in range(2, int(p**0.5) + 1))]
for j, p in enumerate(primes_200[:20], 1):
    st = st * 2 + (n % p == 0)
    cum = conditional_information(st, y)
    if j <= 5 or j in (10, 15, 20):
        print(f"{j:>4}{p:>9}{cum-prev:>16.4f}{cum:>13.4f}")
    if j == 1:
        first = cum - prev
    last = cum - prev
    prev = cum
print(f"  yield falls {first/last:.0f}x over 20 planes; cost per plane is constant")

print("\n  non-residue planes conditional on the sieve {2,3,5}:")
base_state = (n % 2 == 0).astype(np.int64) * 4 + (n % 3 == 0) * 2 + (n % 5 == 0)
base = conditional_information(base_state, y)
for label, extra in [
    ("frac(sqrt n), 8 bins", (np.sqrt(n) % 1 * 8).astype(int)),
    ("sign of cos(2 pi sqrt n)", (np.cos(2 * np.pi * np.sqrt(n)) > 0).astype(int)),
    ("n mod 7 [control: a real plane]", (n % 7 == 0).astype(int)),
]:
    g = conditional_information(base_state * 16 + extra, y)
    print(f"    + {label:<34}{g-base:+.5f} bits")

print("\nB.4 Surfaces needed to isolate primes up to n")
print(f"{'n':>12}{'pi(sqrt n)':>14}")
for Nt in [10**6, 10**9, 10**12]:
    k = sum(1 for _ in range(2, int(Nt**0.5) + 1)
            if all(_ % d for d in range(2, int(_**0.5) + 1)))
    print(f"{Nt:>12.0e}{k:>14,}")
print(f"{'2^2048':>12}{'~1e307':>14}")
