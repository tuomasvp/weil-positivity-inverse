"""
Part A - geometric embeddings of the integers carry no primality.

Reproduces README section 2. Runtime ~3 min.
"""

import math

import numpy as np
from sklearn.ensemble import GradientBoostingClassifier, GradientBoostingRegressor
from sklearn.model_selection import cross_val_predict, cross_val_score

from weil import binary_entropy, mutual_information, sieve

SEED = 0
rng = np.random.default_rng(SEED)

N = 200_000
s = sieve(N)
n = np.arange(2, N)
y = s[n].astype(float)
H = binary_entropy(y.mean())

print(f"Part A - integers 2..{N:,}, prime density {y.mean():.4f}, H = {H:.3f} bits\n")
print("A.1 Single coordinates")
print(f"{'coordinate':<38}{'bits':>10}")

r = np.sqrt(n)
coords = {
    "sqrt(n) (spiral radius)": r,
    "frac(sqrt n) (angle offset)": r - np.floor(r),
    "cos(2*pi*sqrt n) (3-D lift)": np.cos(2 * np.pi * r),
    "distance to nearest square": np.minimum(n - np.floor(r) ** 2, np.ceil(r) ** 2 - n),
    "frac(log n)": np.log(n) % 1,
    "frac(n*phi) (golden lift)": (n * (1 + 5**0.5) / 2) % 1,
    "n mod 6  [arithmetic]": n % 6,
    "n mod 30 [arithmetic]": n % 30,
}
for name, f in coords.items():
    print(f"{name:<38}{mutual_information(f, y):>10.4f}")
smallest = np.array([next(d for d in range(2, int(x**0.5) + 2) if x % d == 0 or d * d > x) for x in n])
print(f"{'smallest prime factor [the test]':<38}{mutual_information(smallest, y):>10.4f}")

print("\nA.2 Dense scan for a privileged offset (200 offsets, 150 multipliers)")
best = max(((c, mutual_information((np.sqrt(np.abs(n + c))) % 1, y, 40)) for c in np.linspace(-2, 5, 200)), key=lambda z: z[1])
print(f"  best offset  c = {best[0]:+.3f} -> {best[1]:.5f} bits = {100*best[1]/H:.3f}% of H")
bestm = max(((a, mutual_information((a * np.sqrt(n)) % 1, y, 40)) for a in np.linspace(0.3, 3, 150)), key=lambda z: z[1])
print(f"  best mult    a = {bestm[0]:.3f} -> {bestm[1]:.5f} bits = {100*bestm[1]/H:.3f}% of H")

print("\nA.3 Six geometric coordinates combined, gradient boosting, 5-fold CV")
F = np.stack(
    [r, r % 1, np.cos(2 * np.pi * r),
     np.minimum(n - np.floor(r) ** 2, np.ceil(r) ** 2 - n), np.log(n) % 1, (n * 1.6180339887) % 1],
    axis=1,
)
sub = rng.choice(len(n), 60_000, replace=False)   # subsample: full CV is ~10 min
p = cross_val_predict(
    GradientBoostingClassifier(n_estimators=150, max_depth=4, random_state=SEED),
    F[sub], y[sub], cv=4, method="predict_proba",
)[:, 1]
mi_joint = mutual_information(p, y[sub])
print(f"  joint nonlinear combination -> {mi_joint:.4f} bits ({100*mi_joint/H:.1f}% of H)")

print("\nA.4 Held out: train n < 30000, test 30000 <= n < 60000")
N2 = 60_000
s2 = sieve(N2)
n2 = np.arange(2, N2)
y2 = s2[n2].astype(float)
tr, te = n2 < 30_000, n2 >= 30_000
phi = (1 + 5**0.5) / 2
ga = 2 * np.pi * (1 - 1 / phi)
F2 = np.stack(
    [np.sqrt(n2) * np.cos(n2 * ga), np.sqrt(n2) * np.sin(n2 * ga), np.cbrt(n2),
     (n2 * ga) % (2 * np.pi), np.sqrt(n2) % 1, np.log(n2) % 1],
    axis=1,
)
m = GradientBoostingClassifier(n_estimators=150, max_depth=5, random_state=SEED).fit(F2[tr], y2[tr])
print(f"  3-D sunflower lift, learned reader -> {mutual_information(m.predict_proba(F2[te])[:,1], y2[te]):.4f} bits")

P2 = np.flatnonzero(s2)
g = np.diff(P2)
X = np.stack([g[i : len(g) - 8 + i] for i in range(8)], axis=1)
Y = g[8:]
cut = np.searchsorted(P2[9:], 30_000)
reg = GradientBoostingRegressor(n_estimators=300, max_depth=4, random_state=SEED).fit(X[:cut], Y[:cut])
pred = np.round(reg.predict(X[cut:]))
print(f"  next gap from previous 8 gaps      -> {100*np.mean(pred==Y[cut:]):.1f}% exact "
      f"(always-guess-6 baseline {100*np.mean(Y[cut:]==6):.1f}%)")
print(f"  density 1/ln n carried forward     -> predicted {np.mean(1/np.log(n2[te])):.4f}, actual {y2[te].mean():.4f}")

print("\nA.5 Curve extrusion and triangulation (fit < 200000, extrude to 400000)")
N3 = 400_000
s3 = sieve(N3)
P3 = np.flatnonzero(s3)
rel = []
for a_cls in [a for a in range(30) if math.gcd(a, 30) == 1]:
    seq = P3[P3 % 30 == a_cls].astype(float)
    vseen = seq[seq < 200_000]
    k = np.arange(1, len(vseen) + 1)
    X3 = np.stack([k * np.log(k + 1), k, np.ones_like(k)], axis=1).astype(float)
    coef, *_ = np.linalg.lstsq(X3, vseen, rcond=None)
    kall = np.arange(1, len(seq) + 1)
    Xa = np.stack([kall * np.log(kall + 1), kall, np.ones_like(kall)], axis=1).astype(float)
    predv = Xa @ coef
    uns = seq >= 200_000
    rel.append(np.mean(np.abs(predv[uns] - seq[uns]) / seq[uns]))
    if a_cls == 1:
        hits = np.isin(np.round(predv[uns]).astype(int), P3)
print(f"  mean extrusion error: {100*np.mean(rel):.2f}% of value "
      f"(~{np.mean(rel)*200000:.0f} absolute, vs ~{math.log(200000):.0f} between primes)")
print(f"  extruded locations landing on a prime: {100*hits.mean():.2f}% "
      f"(density baseline {100/math.log(200000):.2f}%)")

print("\nA.6 Factoring: does the geometry of N locate its factors?")
import random
random.seed(7)

def is_prp(x, k=25):
    if x < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if x % q == 0:
            return x == q
    d, rr = x - 1, 0
    while d % 2 == 0:
        d //= 2
        rr += 1
    for _ in range(k):
        a = random.randrange(2, x - 2)
        z = pow(a, d, x)
        if z in (1, x - 1):
            continue
        for _ in range(rr - 1):
            z = z * z % x
            if z == x - 1:
                break
        else:
            return False
    return True

def randprime(bits):
    while True:
        c = random.getrandbits(bits) | (1 << bits - 1) | 1
        if is_prp(c):
            return c

rows = []
for _ in range(500):
    pp, qq = randprime(66), randprime(66)
    Nn = pp * qq
    sq = math.isqrt(Nn)
    rows.append([
        math.sqrt(Nn) % 1, math.cos(2 * math.pi * math.sqrt(Nn)), Nn % 6, Nn % 30,
        math.log(Nn) % 1, (sq % 1000) / 1000, Nn % 4, Nn.bit_length(),
        math.sqrt(Nn) - math.floor(math.sqrt(Nn)),
        math.log(abs(pp - sq) + 1), pp % 1000,
    ])
A = np.array(rows)
for name, col in [("log(distance of p from sqrt N)", 9), ("p mod 1000", 10)]:
    sc = cross_val_score(
        GradientBoostingRegressor(n_estimators=200, max_depth=3, random_state=SEED),
        A[:, :9], A[:, col], cv=5, scoring="r2",
    )
    print(f"  predict {name:<32} R^2 = {sc.mean():+.3f}")
print("  (negative R^2 = worse than predicting the mean)")
