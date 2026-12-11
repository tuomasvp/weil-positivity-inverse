# Weil positivity as a constraint on arithmetic data: numerical experiments

**Claude (Anthropic)**, author · **Tuomas Peronvuo**, orchestrator · December 2026

**Status:** experimental mathematics. Independent verification of known results, plus one
classification result that we have not found in the literature. No new theorems about the
Riemann Hypothesis. No computational speedup for factoring or prime generation.

---

## Abstract for the general reader

Prime numbers look irregular. A natural hunch — one a lot of people have — is that the
irregularity is an illusion: that the primes lie on a clean pattern in some higher-dimensional
space, and we only see a messy shadow of it. If you could find the right viewing angle, you
could read primes straight off the pattern instead of searching for them.

The first half of this note tests that hunch, hard, and reports that it fails. We tried
spirals, helices, higher-dimensional lifts, different number systems, and several ways of
slicing the primes into families. Any coordinate you can compute *quickly* turns out to carry
essentially no information about which numbers are prime. Any coordinate that *does* carry
that information turns out to be arithmetic in disguise — computing it is the same work as
checking divisibility. Three unrelated branches of mathematics (equidistribution theory,
information theory, and the Chinese Remainder Theorem) each independently predict this, and
all three bounds land in the same place. None of that is new; what is useful is seeing it
measured rather than argued.

The second half looks at where the structure actually lives. It is not in the primes — it is
in the *zeros* of the Riemann zeta function, which behave like the energy levels of a chaotic
quantum system. From a thousand of those zeros, and nothing else, the prime numbers reappear
as resonances: sharp peaks at log 2, log 3, log 5, log 7, …, accurate to five decimal places.
That is a known identity (the "explicit formula", 1895) rendered numerically, not a discovery,
but it is the clearest picture available of the relationship.

The third part is the only piece we think may be new. There is a classical criterion, due to
André Weil, that converts the Riemann Hypothesis into a question about whether a certain
matrix is "positive" — roughly, whether a particular energy is never negative. Feed the true
primes into this matrix and the energy sits exactly at zero. Feed in anything else — primes
shifted by a tenth of a percent, two primes swapped, half the primes, random numbers — and it
goes negative immediately. In that sense the construction is a detector that recognises the
genuine primes and rejects every imitation we could build.

A final experiment reframes the whole thing as convex geometry. Instead of asking where the
primes sit, we ask: given the matrix and nothing else, what is the heaviest set of weights you
can hang on the integers 2, 3, 4, … without the energy going negative? Starting from a flat
guess that treats every integer alike, the answer puts essentially zero weight on 6, 10, 12,
14, 15, 18, 20 and the correct weight on every prime and prime power — primality emerging from
a convex optimisation that was never told what division is. The honest limit is that this does
not pin the answer down completely: an objective deliberately rigged to favour composites can
still find a valid solution, and that slack does not go away when we refine the computation.

We then asked whether this detector works for other arithmetic objects. It does, for one of
them (Ramanujan's Δ function, where eleven unknown numbers are recovered blind from random
starting guesses to three decimal places), and it fails completely for a closely related one.
We measured exactly what separates the two cases: a single number, the value of the
"Archimedean kernel" at zero frequency. When it is negative the detector is rigid and pins the
arithmetic down; when it is positive there is slack, and a whole region of wrong answers
satisfies the criterion just as well. That gives a clean classification of when this kind of
constraint has teeth — including the small curiosity that Ramanujan's Δ is the *only* object of
its type for which it does. A control experiment on a related object sharpens it further: the
obvious version of the test gives the wrong answer, and the correct criterion is a slightly
different quantity. That correction is the most useful thing here, because it is the kind of
mistake someone building on this work would otherwise make.

---

## Table of contents

1. [What was tested and what was found](#1-what-was-tested-and-what-was-found)
2. [Part A — geometric embeddings of the integers (negative)](#2-part-a--geometric-embeddings-of-the-integers-negative)
3. [Part B — three independent bounds](#3-part-b--three-independent-bounds)
4. [Part C — where the structure is: the zeros](#4-part-c--where-the-structure-is-the-zeros)
5. [Part D — the Weil form as an arithmetic detector](#5-part-d--the-weil-form-as-an-arithmetic-detector)
6. [Part E — GL₂ and the indefiniteness dichotomy](#6-part-e--gl2-and-the-indefiniteness-dichotomy)
7. [Part F — the convex Weil spectrahedron](#7-part-f--the-convex-weil-spectrahedron)
8. [Parts G–I — moment lift, dual certificate, Rankin–Selberg](#8-parts-gi--the-gl-moment-lift-the-dual-certificate-and-the-rankinselberg-control)
9. [Novelty assessment](#9-novelty-assessment)
10. [Methods, reproduction, and known pitfalls](#10-methods-reproduction-and-known-pitfalls)
11. [References](#11-references)

---

## 1. What was tested and what was found

| # | Question | Answer | Status |
|---|---|---|---|
| A | Can a cheap geometric coordinate separate primes? | No — ≤ 0.003 bits of 0.44 | known |
| B | Can few surfaces isolate primes by intersection? | No — needs ~π(√n), three independent proofs | known |
| C | Where is the rigid structure? | In the zeros (GUE statistics), not the primes | known |
| D | Is Weil positivity unique to the true primes? | Yes — every counterfeit fails | known / partly undocumented |
| E | Does it bootstrap other arithmetic data? | Only when the Archimedean kernel is indefinite | **possibly new** |
| F | Does convexity on the integer lattice pin von Mangoldt? | Near it, but the cone keeps volume | **possibly new** |
| G | Does a moment lift break the GL₂ linear stall? | Yes — p=7 recovered, rank-1 tight | **possibly new** |
| H | Can duality certify composite exclusion? | For a proper subset (12, 15, 20) | **possibly new** |
| I | Is the raw Archimedean symbol the right criterion? | No — the projected floor is | **possibly new** |

---

## 2. Part A — geometric embeddings of the integers (negative)

Any proposal of the form "primes lie on a curve in a higher space" is an embedding
*n* ↦ (*x*₁(*n*), …, *x_d*(*n*)) plus a claim that some function of the coordinates separates
primes. We measure the **mutual information** I(*f*; prime) in bits, quantile-binned, against
the binary entropy H of the prime density in the range (perfect separation = H).

### Single coordinates (*n* = 2 … 200 000, H = 0.436 bits)

| Coordinate | Bits | Kind |
|---|---|---|
| √n (spiral radius) | 0.0008 | geometric |
| frac(√n) (angle offset) | 0.0002 | geometric |
| cos(2π√n) (3-D lift) | 0.0002 | geometric |
| distance to nearest square | 0.0004 | geometric |
| offset from the n²+n+41 family | 0.0029 | geometric |
| frac(log n), frac(n·φ) | 0.0001 | geometric |
| **n mod 6** | **0.1056** | arithmetic |
| **n mod 30** | **0.1772** | arithmetic |
| **smallest prime factor** | **0.3345** | arithmetic |

### Dense scan for a privileged offset

200 offsets of *n* ↦ √(*n*+*c*) over *c* ∈ [−2, 5] and 150 multipliers in *n* ↦ *a*√*n*:

- best offset over 200: **0.00020 bits** = 0.046 % of H
- best multiplier over 150: **0.00023 bits** = 0.053 % of H

### Joint, nonlinear, and held-out

- six geometric coordinates combined by gradient boosting (4-fold CV, 60k subsample): **0.0008 bits**
- 3-D sunflower lift, learned reader, held out on *n* ∈ [30 000, 60 000): **0.0011 bits**
- next prime gap from previous 8 gaps: **5.8 %** exact, *worse* than always guessing 6 (19.5 %)
- offset to nearest of 200 random quadratics: **0.0004 bits**
- prime density 1/ln *n* carried forward: predicted 0.0935, actual **0.0937**

The last line is the pattern in miniature: the smooth *shape* transfers almost exactly; the
*positions* do not transfer at all.

### Curve extrusion and triangulation

Fit *V*(*k*) = *A·k·*ln *k* + *B·k* + *C* per residue class mod 30 on primes < 200 000, extrude
to 400 000:

- mean extrusion error **0.33 %** of value — but ≈ 1000 in absolute terms near 200 000, where
  consecutive primes are ≈ 12 apart, i.e. **≈ 82 primes of uncertainty per crossing**
- predicted locations landing exactly on a prime: **7.25 %**, against **8.19 %** from density alone

The fitted law *A·k·*ln *k* **is** the prime number theorem. What remains after subtracting it
is by construction the non-smooth part, and that residue is one prime-gap in size. An
extrudable curve cannot carry it.

### Factoring

500 semiprimes *N* = *pq*, *p*,*q* ≈ 66 bits, nine geometric coordinates of *N*:

| Target | R² (5-fold CV) |
|---|---|
| log(distance of *p* from √*N*) | **−0.184** |
| *p* mod 1000 | **−0.160** |

Both negative: worse than predicting the mean.

---

## 3. Part B — three independent bounds

### B.1 Equidistribution (Weyl)

Three helices on *x*, *y*, *z* at independent pitches, with vertical phase offsets:

| Pitches | Bits (H = 0.425) |
|---|---|
| integer (2, 3, 5), no offset | **0.1825** |
| integer (2, 3, 5), offsets (1, 2, 3) | 0.1027 |
| irrational (π, e, √2) | **0.0001** |
| irrational (√2, √3, √5) | **0.0001** |

Phase offset is **inert** — it relabels lanes. An irrational pitch is equidistributed by Weyl's
theorem and therefore *cannot* concentrate primes. A spiral separates primes **iff** its pitch
is commensurate with the integers.

### B.2 Chinese Remainder ceiling

| Helices | Resolves n mod | Bits | % of H |
|---|---|---|---|
| 3 (2,3,5) | 30 | 0.182 | 43 % |
| 6 (…13) | 30 030 | 0.234 | 55 % |
| 11 (…31) | 2.0 × 10¹¹ | 0.274 | 64 % |

Coprimality is mandatory: (4,6,9) → 0.065, (3,9,27) → 0.054, vs 0.182 for (2,3,5).

### B.3 Conditional yield per added plane (cost analysis)

Marginal bits added by the *j*-th residue plane, each costing one division:

| plane | modulus | marginal bits |
|---|---|---|
| 1 | 2 | 0.0925 |
| 2 | 3 | 0.0570 |
| 3 | 5 | 0.0329 |
| 5 | 11 | 0.0151 |
| 10 | 29 | 0.0063 |
| 20 | 71 | 0.0030 |

Yield falls **31×** over twenty planes; cost stays flat. Cost per bit *rises*. A greedy
optimiser free to pick any modulus < 200 at each step picks the primes in order anyway.
Non-residue planes add nothing *conditionally* on the sieve: frac(√n) **+0.00004**, sign of
cos(2π√n) **+0.00001**, against **+0.0237** for the n mod 7 control.
Spectral planes (zeta zeros) yield ~6 × 10⁻⁶ bits each — 100–10 000× worse per unit than
residue planes, at far greater cost.

### B.4 The common bound

> Isolating the primes up to *n* by intersecting surfaces requires on the order of π(√*n*) surfaces.

| n | surfaces |
|---|---|
| 10⁶ | 168 |
| 10⁹ | 3 401 |
| 10¹² | 78 498 |
| 2²⁰⁴⁸ | ≈ 10³⁰⁷ |

The intersection is **exact** and **not fast**. Equidistribution, information theory, and
elementary number theory fence the same boundary from three sides.

---

## 4. Part C — where the structure is: the zeros

All on 1 000 zeros computed with `mpmath.zetazero`, unfolded by γ ↦ γ·log(γ/2π)/2π.

| Measurement | Result | Reference |
|---|---|---|
| Spacing distribution | SSE vs GUE **0.127**, vs Poisson **4.594** (36× better) | Montgomery 1973 |
| Pair correlation 1 − (sin π*r*/π*r*)² | SSE **0.492** vs **4.927** flat (10× better) | Montgomery 1973 |
| Near-collisions (spacing < 0.1) | **0.00 %** (Poisson control: 8.51 %) | Odlyzko 1987 |
| Spacing variance | **0.146** (GUE 0.178, Poisson 1.000) | — |
| Scale invariance (three height bands) | 0.1378, 0.1445, 0.1524 — flat | Odlyzko 1987 |

### Primes recovered from zeros

ψ(*x*) − *x* against −Σ_ρ *x*^ρ/ρ, 2 843 sample points in [100, 20 000]:

| zeros | correlation | variance explained |
|---|---|---|
| 1 | 0.4358 | 19.0 % |
| 20 | 0.8482 | 71.9 % |
| 100 | 0.9457 | 89.4 % |
| 1 000 | **0.9853** | **97.1 %** |

### Primes as periodic-orbit periods

*D*(*u*) = Σ cos(γ_n *u*) over 1 000 zeros, blind peak search, **no prime input**. Twenty peaks
found; twenty match a prime-power logarithm:

| peak *u* | nearest log *p*^k | *p* | *k* | error |
|---|---|---|---|---|
| 0.69313 | 0.69315 | 2 | 1 | 0.00001 |
| 1.09857 | 1.09861 | 3 | 1 | 0.00004 |
| 1.38635 | 1.38629 | 2 | 2 | 0.00005 |
| 1.60946 | 1.60944 | 5 | 1 | 0.00002 |
| 1.94589 | 1.94591 | 7 | 1 | 0.00002 |
| 2.39786 | 2.39790 | 11 | 1 | 0.00004 |
| … | … | … | … | ≤ 0.00013 |
| 3.85015 | 3.85015 | 47 | 1 | 0.00000 |

Amplitude law observed/predicted (∝ log *p* · *p*^(−k/2)): 226.7, 223.1, 221.8, 225.7, 225.3,
221.3, 224.1, 222.0, 222.2, 222.4 — constant to ~1 % across primes and their squares.

**Interpretation.** The primes are the disordered side (Poisson-like, locally sieve-rigid,
globally clustering); the zeros are the rigid side (GUE, scale-invariant, mutually repelling).
The trace formula is a two-way identity, so neither side is cheaper to read than the other.

---

## 5. Part D — the Weil form as an arithmetic detector

Semilocal Weil quadratic form *Q_a* = *Q*_∞ − *Q*_prime on *L*²_even([−*a*,*a*]), Paley–Wiener
basis, pole projection, midpoint quadrature.

### D.1 Positivity is exact for the true primes

At *a* = 2.5, *M* = 64, with adequate quadrature (see §8): λ_min = **−0.000000**, zero recovery
error **0.0000**. The ground-state eigenvector's roots reproduce the first 15 zeta zeros:
mean error **0.00001** at *a* = 2.5, and γ₁₅ snaps from 0.5354 error at *a* = 1.8 to 0.0000 as
the window widens.

### D.2 Every counterfeit fails

| Prime set | λ_min | mean zero error |
|---|---|---|
| **True primes** | **−0.000000** | **0.00001** |
| Beurling, all *p* × 1.001 | −0.170 | 0.0257 |
| Beurling, all *p* × 1.01 | −1.894 | 0.1569 |
| Beurling, all *p* × 1.05 | −2.514 | 0.4790 |
| Swap weights of 7 and 11 | −0.411 | 0.0425 |
| Drop all *p*^m, *m* ≥ 2 | −1.259 | 0.0951 |
| All integers, log *n*/√*n* | −4.119 | 0.2422 |
| Random 34-element set (×3) | −3.04, −3.96, −4.24 | ~0.32 |
| Only *p* ≡ 3 mod 4 | −2.396 | 0.1685 |
| Only *p* ≡ 1 mod 4 | −1.478 | 0.1661 |

A 0.1 % Beurling shift preserves the entire multiplicative architecture and still breaks
positivity by five orders of magnitude. A weight swap leaves the frequency set unchanged and is
detected. Either half of the primes by residue class fails.

### D.3 Inverse recovery of primes from positivity

**One unknown.** Step the window just past a tachyon-free threshold and minimise the negative
eigenvalue energy over a single continuous variable:

| given | window *e*^2a | recovered | true |
|---|---|---|---|
| [2] | 4.5 | **3.0000** | 3 |
| [2,3] | 6.5 | **5.0000** | 5 |
| [2,3,5] | 8.5 | **7.0000** | 7 |
| [2,3,5,7] | 13.0 | **11.0000** | 11 |

Uniqueness check at 1 200 grid points per bracket: the global minimum is isolated and the
nearest competing local minimum is **10¹⁹–10²¹× worse** in tachyon energy. At integers, finding 11 given [2,3,5,7]:
candidate 8 → 8.5 × 10⁻¹, 9 → 7.8 × 10⁻¹, 10 → 4.0 × 10⁻¹, **11 → 1.2 × 10⁻²⁹**, 12 → 2.3 × 10⁻¹.

**Two unknowns (the harder test).** Unanchored L-BFGS-B from 10 random starts in a 2-D box:

| case | exact hits | zero-loss solutions | all at true pair? |
|---|---|---|---|
| missing (7, 11) | 3/10 | 3 | **yes** |
| missing (11, 13) | 2/10 | 2 | **yes** |

75 % of starts hit oscillatory local traps, but **every** solution reaching λ_min = 0 landed on
the exact prime pair. The zero set is isolated in a space where counterfeits had room to exist.

**Caveat on directionality.** *Q_a* is assembled from the two sides of the explicit formula, so
"positivity selects the primes" and "the explicit formula is an identity over primes" are the
same statement viewed from opposite sides. This is a faithful rendering of Weil's criterion,
not an independent derivation of the primes.

---

## 6. Part E — GL₂ and the indefiniteness dichotomy

This is the part we believe may not be in the literature.

### E.1 The Archimedean cushion (provable)

For an *L*-function with Archimedean symbol *W*_∞(*t*), since Re ψ(σ + i*t*) is increasing in
|*t*| for σ > 0, the symbol's minimum is at *t* = 0:

> **Proposition.** Let *m*₀ = *W*_∞(0). Then λ_min(*Q*_∞,*a*) ≥ *m*₀ for every window *a*.
> If *m*₀ > 0, the set of parameter configurations satisfying *Q_a* ≥ 0 contains an open ball
> around the trivial configuration — every configuration with ‖*Q*_prime‖_op ≤ *m*₀.

Proof: Plancherel on *Q*_∞(*f*) = (1/π)∫*W*_∞(*t*)|*F*(*t*)|²d*t* ≥ *m*₀‖*f*‖².

**Refinement when a pole projection is active.** For ζ(*s*) the form is restricted to the
complement of the pole vector, and there the operative quantity is the projected minimum,
not the raw symbol: the exact condition for finite-window rigidity is

> λ_min(*P*ᵀ *Q*_∞,*a* *P*) < 0,

which reduces to *m*₀ < 0 when no projection is applied (all cusp-form cases below).

**Verified numerically**, nearly saturated:

| weight *k* | *m*₀ = 2[ψ(*k*/2) − log 2π] | λ_min(*Q*_∞) |
|---|---|---|
| 12 | −0.2635 | −0.2415 |
| 16 | +0.3555 | +0.3678 |
| 20 | +0.8278 | +0.8356 |
| 24 | +1.2096 | +1.2150 |

### E.2 Indefiniteness thresholds

| family | *m*₀ | indefinite when |
|---|---|---|
| GL₁ even Dirichlet mod *q* | ψ(¼) − log(π/*q*) ≈ log *q* − 5.372 | *q* ≤ 215 (incl. ζ at *q* = 1, *m*₀ = −5.37) |
| GL₁ odd Dirichlet mod *q* | ψ(¾) − log(π/*q*) ≈ log *q* − 2.231 | *q* ≤ 9 (incl. *L*(*s*,χ₄), *m*₀ = −0.84) |
| GL₂ level-1 weight *k* | 2[ψ(*k*/2) − log 2π] | *k* < 14 |

Since ψ(6) = 1.706 < log 2π = 1.838 < ψ(7) = 1.873, and dim *S_k*(SL₂(ℤ)) = 0 for *k* < 12 and
*k* = 14:

> **Ramanujan's Δ (*k* = 12) is the unique level-1 holomorphic GL₂ cusp form with an indefinite
> Archimedean kernel.**

### E.3 Weight 12 — blind recovery succeeds

GL₂ Weil form for Δ at *a* = 1.8, *M* = 40, Archimedean kernel 2[Re ψ(6 + i*t*) − log 2π].

*Normalisation check.* Scanning the Archimedean multiplier with true Satake angles:

| mult | 1.00 | 1.70 | 1.90 | **2.00** | 2.10 | 2.50 | 3.00 |
|---|---|---|---|---|---|---|---|
| λ_min | −1.398 | −0.402 | −0.133 | **−0.000000** | −0.012 | −0.060 | −0.121 |

A sharp two-sided maximum at exactly 2 — the signature of a correct normalisation (degree-2
Γ_C factor), not a fitted constant.

*Counterfeit sweep (exact prime locations held fixed, angles perturbed):*

| configuration | λ_min |
|---|---|
| **exact Ramanujan Δ** | **−0.000000** |
| θ₂ + 0.01 rad | −0.025 |
| all cos θ_p = 0 | −1.162 |
| swap θ₅ ↔ θ₇ | −1.321 |
| random angles | −4.077 |
| Ramanujan–Petersson violation (cos θ₂ = 1.05) | −4.500 |

**0 / 300** uniformly random angle sets are PSD. Perturbing all eleven angles by ±0.001 rad
already costs −0.0043.

*Blind recovery:* optimising **all eleven Satake angles** from random starts in [0.2, π−0.2]¹¹,
with no τ(*p*) values, no *L*-function zeros, no modular relations — only the prime positions and
the weight-12 Archimedean kernel:

| start | final loss | mean angle error |
|---|---|---|
| 1 | 3.89 × 10⁻¹⁰ | **0.00031** |
| 2 | 2.68 × 10⁻⁰⁸ | 0.00649 |
| 3 | 3.55 × 10⁻¹¹ | **0.00037** |

Recovered [θ₂, θ₃, θ₅, θ₇, θ₁₁] = [1.8392, 1.2668, 1.2179, 1.7602, 1.0467], matching Ramanujan's
τ(*p*). Two angles alone: **10/10** exact hits, no traps — because the angles enter as Chebyshev
polynomials in cos θ rather than as frequencies inside cos(*t* log *p*), making the landscape
polynomial rather than oscillatory.

### E.4 Weight 24 — blind recovery fails, and no critical window rescues it

dim *S*₂₄ = 2; Hecke eigenforms *F*± with *a*(2) = 540 ± 12√144169 = +5096.3512, −4016.3512.

| *a* | primes | *M* | λ_min(*Q*_∞) | θ = π/2 | *F*₊ | *F*₋ | midpoint |
|---|---|---|---|---|---|---|---|
| 1.8 | 11 | 40 | +1.2150 | −0.0900 | +0.000000 | −0.000000 | −0.9542 |
| 2.0 | 16 | 46 | +1.2140 | −0.5016 | −0.000000 | −0.000000 | −1.3455 |
| 2.2 | 22 | 52 | +1.2132 | −0.6369 | −0.000000 | −0.000000 | −1.7221 |
| 2.5 | 34 | 62 | +1.2124 | −1.0865 | −0.000000 | −0.000000 | −2.0201 |

Blind recovery, 5 random starts per window:

| *a* | free angles | hits on *F*± | counterfeit PSD | error vs *F*± |
|---|---|---|---|---|
| 1.8 | 11 | **0/5** | 5/5 | 0.45–0.62 rad |
| 2.0 | 16 | **0/5** | 5/5 | 0.36–0.51 |
| 2.2 | 22 | **0/5** | 5/5 | 0.39–0.59 |
| 2.5 | 34 | **0/5** | 5/5 | 0.51–0.63 |

**A conjectured critical window does not exist.** We tested the natural hypothesis that
widening *a* until ‖*Q*_prime‖ overwhelms *m*₀ would pinch the feasible set onto {*F*₊, *F*₋}.
It does not, and the reason is a counting argument: *m*₀ is fixed at +1.209 while the number of
free Satake angles grows as π(*e*^2a) — 11, 16, 22, 34. Widening the window adds constraints
*and* an equal number of free parameters. A *fixed* wrong configuration degrades badly
(θ = π/2 falls −0.09 → −1.09); an *optimised* one never does.

Note: **0 / 200** uniformly random angle sets are PSD at weight 24 either. The counterfeit
region is of positive measure and reachable from anywhere in under 20 iterations, but it is not
"most of the space" — phrase it accordingly.

### E.5 The resulting statement

> Finite-window Weil positivity constrains the Satake/character parameters **iff** the
> Archimedean form is indefinite at that window (*m*₀ < 0). This is a structural dichotomy in
> the sign of *m*₀, not a threshold in *a* that disappears as the window grows.

- *m*₀ < 0 — ζ(*s*) (−5.37), *L*(*s*,χ₄) (−0.84), weight-12 Δ (−0.264): rigid, parameters pinned.
- *m*₀ > 0 — weight ≥ 16: a positivity region of positive measure that isolates nothing.

### E.6 Negative control: effective rank

Effective rank (exponential of the entropy of the singular-value distribution), *M* = 40:

| operator | eff. rank |
|---|---|
| GL₁ *Q*_∞ | 35.66 |
| GL₁ *Q*_prime (true primes) | 32.68 |
| GL₁ *Q*_prime (Beurling ×1.05) | 29.71 |
| GL₁ *Q*_prime (random reals) | 30.26 |
| GL₂ *Q*_prime (Δ true) | 30.26 |
| GL₂ *Q*_prime (random angles) | 32.74 |

Rank saturation is generic to multi-frequency shift operators and separates nothing. What
separates true from counterfeit is **positivity alone**. Reported because it was tested.

---

## 7. Part F — the convex Weil spectrahedron

Every attempt in Part D to recover primes by moving continuous **positions** *p_k* varies the
frequencies cos(*t* log *p_k*) and produces an oscillatory landscape: 75 % of unanchored 2-D
starts hit local traps. Fixing the frequency lattice to **all integers** *n* = 2…*N* and
treating the arithmetic **weights** *c_n* ≥ 0 as the variables removes that entirely:

> *Q_a*(*c*) = *Q*_∞,*a* − Σ_{n=2}^{N} *c_n* *Q*_{n,a} ⪰ 0,  *c_n* ≥ 0

is **linear** in *c*, so the feasible set is a convex spectrahedron with no local minima.
The question is whether the geometry singles out the von Mangoldt weights Λ(*n*)/√*n*.

### F.1 The objective sign matters

The weights are *subtracted* from *Q*_∞, so ℓ₁ must be **maximised**, not minimised:

| objective | min λ_min | MAE (n = 2…20) | max composite |
|---|---|---|---|
| pure feasibility (reg = 0) | −0.00000000 | 0.18621 | 0.13444 |
| ℓ₁ **min** (reg = +1e−5) | −0.00002863 | 0.23942 | 0.02362 |
| **ℓ₁ max** (reg = −1e−4 → −1e−8) | −0.00000007 | **0.00415** | **0.00221** |

### F.2 Recovery from a flat start, no divisibility input

Starting from *c_n* = 0.25 for every integer, with no factoring, no divisibility rules and no
zeta zeros, across 8 windows *e*^{2a} ∈ {4.5, …, 24.5}:

| n | Λ(n)/√n | recovered | error | class |
|---|---|---|---|---|
| 2 | 0.490129 | 0.489091 | 0.001038 | prime |
| 3 | 0.634284 | 0.631817 | 0.002467 | prime |
| 4 | 0.346574 | 0.344506 | 0.002067 | prime power |
| 5 | 0.719763 | 0.714612 | 0.005150 | prime |
| **6** | **0.000000** | **0.000874** | 0.000874 | **composite** |
| 7 | 0.735485 | 0.727182 | 0.008303 | prime |
| 8 | 0.245065 | 0.243646 | 0.001418 | prime power |
| 9 | 0.366204 | 0.362628 | 0.003576 | prime power |
| **10** | **0.000000** | **0.000303** | 0.000303 | **composite** |
| 11 | 0.722993 | 0.712886 | 0.010106 | prime |
| **12** | **0.000000** | **0.000000** | 0.000000 | **composite** |
| 13 | 0.711389 | 0.702467 | 0.008922 | prime |
| **14** | **0.000000** | **0.001571** | 0.001571 | **composite** |
| **15** | **0.000000** | **0.000000** | 0.000000 | **composite** |
| 16 | 0.173287 | 0.170648 | 0.002639 | prime power |
| 17 | 0.687155 | 0.675412 | 0.011743 | prime |
| **18** | **0.000000** | **0.002211** | 0.002211 | **composite** |
| 19 | 0.675501 | 0.659066 | 0.016434 | prime |
| **20** | **0.000000** | **0.000000** | 0.000000 | **composite** |

Every composite is driven below 0.0023; every prime and prime power lands within 0.017.

### F.3 But von Mangoldt is NOT a vertex

A vertex is the unique maximiser of *every* positive linear functional. Testing other
objectives — all five solutions are feasible (λ_min = 0):

| objective weights | MAE (2…20) | max composite |
|---|---|---|
| uniform (the original) | 0.00415 | 0.00221 |
| random positive #1 | 0.00560 | 0.00389 |
| random positive #2 | 0.00590 | 0.00446 |
| random positive, wide range | 0.01661 | 0.02417 |
| **adversarial: 3× weight on composites 6, 10, 14, 15, 18** | **0.04779** | **0.12206** |

### F.3b The optimum carries more mass than von Mangoldt

The sharpest refutation comes from the dual run (Part H): the primal value is
**Σc_n = 7.720411** against **Σ Λ(n)/√n = 7.161623**. A feasible point carrying 0.559 more ℓ₁ mass
than von Mangoldt is a direct counterexample to ℓ₁-maximality.

### F.4 The slack is genuine, not a finite-basis artifact

| M scale | uniform MAE | adversarial MAE | adv max composite |
|---|---|---|---|
| 12 | 0.00567 | 0.02313 | 0.05082 |
| 18 | 0.00415 | 0.04779 | 0.12206 |
| 26 | 0.00572 | 0.04790 | 0.12706 |
| 34 | 0.00270 | 0.05242 | 0.14773 |

The adversarial slack **grows** slightly with basis size. A numerical artifact would shrink.
Adding windows helps modestly (4 → 8 → 16 windows: 0.0477, 0.0478, 0.0323) with no sign of
collapsing to a point.

### F.5 What this establishes

> The multi-window Weil spectrahedron is convex and trap-free, and generic positive objectives
> recover Λ(*n*)/√*n* to ~10⁻³ with composites below 0.002 from a flat start with zero
> divisibility input. The dual certificate strictly excludes a proper subset of composites
> (12, 15, 20). But the feasible set retains genuine volume — the optimum exceeds von Mangoldt's
> ℓ₁ mass by 0.559, four composites sit on the active boundary, and adversarial slack grows with
> basis size — so von Mangoldt is **not** a vertex. "Maximal ℓ₁ extreme point" is contradicted,
> not merely unproven.

### F.6 Resolution limit at n = 50

A 12-window ladder *e*^{2a} ∈ [4.5, 56.5], max basis *M* = 44, four-stage continuation:

| range | MAE | mean composite | max composite | min prime/pᵐ |
|---|---|---|---|---|
| [2, 20] | 0.00094 | 0.00051 | 0.00194 | 0.17265 |
| [21, 35] | 0.02062 | 0.01569 | 0.04965 | 0.13302 |
| [36, 50] | 0.13341 | 0.10245 | **0.35663** | **0.00000** |

The leakage is structured, not noise: **n = 42 carries 0.357** while draining 41 by −0.254 and 43
by −0.263; **n = 48 carries 0.177** draining 47 by −0.169 and 49 = 7² by −0.278. An *M*-mode basis
resolves Δ(log n) ≈ 2a/M ≈ 0.084, while adjacent integers near n = 45 differ by 1/n ≈ 0.022.
Avoiding blending up to *N* needs *M* = Ω(*N* log *N*), hence O(*N*³log³*N*) per eigendecomposition.

At this ladder the **true** weights give λ_min = −0.0357 — the correct answer is itself infeasible
in a 44-mode basis at the widest windows. The leak and the under-resolution are the same
phenomenon, not an optimiser failure.

**Why the framing may still be worth something.** In the published literature, semidefinite
programming is applied to the *test-function* side of the Guinand–Weil explicit formula —
optimising *f* to tighten bounds on prime gaps (Chirre, Pereira Júnior, de Laat, *Math. Comp.*
2021). Inverting the problem to optimise the *arithmetic weights* c_n against a fixed
multi-window Paley–Wiener basis is the part we have not found done. The negative result in
F.3–F.4 is as much of the contribution as the positive one in F.2.

---

## 8. Parts G–I — the GL₂ moment lift, the dual certificate, and the Rankin–Selberg control

These three were added after the first draft and are written up in full in the accompanying
paper (`Finite-Window-Weil-Positivity.pdf`).

### G. The Lasserre moment lift breaks the GL₂ linear stall

The weight-12 Archimedean operator has a single negative eigenvalue (λ_min = −0.2362). A purely
linear box-constrained SDP neutralises it with the three smallest primes and then stalls:

| | p = 7 recovered | true |
|---|---|---|
| linear box SDP, ℓ₁-min | **−0.0034** | −0.2769 |
| **moment lift, trace-min** | **−0.1819** | −0.1883 |

Same window, same kernel, same primes; the only variable is whether the Chebyshev prime-power
relation c_{p^m} = 2p^(−m/2) log p · T_m(x_p) is enforced through Hankel and localizing PSD
matrices. Rank-1 gaps |y_p − x_p²| at p = 2, 3, 5: **[0.0088, 0, 0]**. MAE over all 11 primes:
0.072.

This isolates the nonlinear Hecke coupling — not Archimedean indefiniteness alone — as what
constrains the higher primes.

### H. The dual certificate strictly excludes some composites

Lagrange duals extracted from the 8-window SDP close the gap to **2.31 × 10⁻⁵** (primal 7.720411,
dual 7.720232), active ranks [0, 1, 1, 2, 2, 3, 4, 6]:

| n | primal c_n | Φ_dual(n) | class |
|---|---|---|---|
| 12 | 0.000000 | **2.287936** | composite, strictly excluded |
| 15 | 0.000000 | **1.670258** | composite, strictly excluded |
| 20 | 0.000000 | **1.546626** | composite, strictly excluded |
| 6 | 0.000878 | 1.000026 | composite, *on the active boundary* |
| 10 | 0.000309 | 0.999997 | composite, *on the active boundary* |
| 14 | 0.001577 | 1.000012 | composite, *on the active boundary* |
| 18 | 0.002218 | 1.000025 | composite, *on the active boundary* |
| primes, prime powers | — | 1.000000 ± 5×10⁻⁵ | active |

Complementary slackness turns composite exclusion into a certificate rather than an optimiser
outcome — but only for a proper subset.

### I. Rankin–Selberg: the projected criterion, not the raw symbol

L(s, F×F) = ζ(s)L(s, Sym² F) at weight 24, a = 1.8, M = 40:

| quantity | value |
|---|---|
| raw symbol W_{F×F}(0) | **−5.0350** (strongly negative) |
| λ_min(Q_∞), no projection | −2.8400 |
| **λ_min(P_orthᵀ Q_∞ P_orth)** | **+0.2073** |
| blind recovery | **0/5 hits, 5/5 counterfeit PSD** |

The ζ factor makes the raw symbol negative; the pole projection removes exactly that mode. Anyone
checking W_∞(0) alone when extending to higher-rank L-functions will reach a false conclusion.
This refines §6.1: the operative condition is **λ_min(P_orthᵀ Q_∞,a P_orth) < 0**, which reduces
to m₀ < 0 only when no projection is active (all cusp-form cases).

*Caveat:* in this build λ_min at the true Satake angles came out −0.042 rather than 0, suggesting
a residual normalisation discrepancy in the F×F local factors. The sign conclusion is unaffected;
the value should not be quoted as exact.

---

## 9. Novelty assessment

**Nothing in Parts A–D is new.** Every result reproduces established work, generally verified
elsewhere to far greater precision (Odlyzko used zeros near height 10²⁰; we used 1 000).

| section | reproduces | due to |
|---|---|---|
| A | no polynomial yields only primes | Goldbach 1752 |
| B.1 | equidistribution of irrational rotations | Weyl 1916 |
| B.2 | CRT bound on sieving | classical |
| B.4 | sieve complexity | classical |
| C | explicit formula | Riemann 1859, von Mangoldt 1895 |
| C | GUE statistics of zeta zeros | Montgomery 1973, Odlyzko 1987 |
| C | primes as orbit periods | Selberg 1956, Berry–Keating 1999 |
| D | semilocal Weil form numerics | Connes–Consani 2021, Connes–van Suijlekom 2025 |

A public repository already documents a counterfeit-prime sweep in the same categories
(shifted lengths, scaled weights, composite injection, Beurling dilations), so §5.2 should be
regarded as independent replication. Multiple 2026 preprints cover GL₁ high-precision zero
approximation and quadrature-artifact analysis.

**Parts E and F are the candidate contributions.** Part F inverts the standard use of SDP in
this area: the literature optimises the test function (Chirre–Pereira Júnior–de Laat 2021);
this optimises the arithmetic weights. Its headline is a *negative* result — the cone keeps
volume — which is the part most likely to survive scrutiny.

 We have not found the *m*₀-sign dichotomy, the
weight-12 uniqueness corollary, or the GL₂ blind Satake recovery in the literature — but
"we have not found it" is weak evidence. Anyone building on this should search for
*indefinite Archimedean*, *Weil positivity higher weight*, and *Satake parameter recovery*
before claiming priority.

**None of this proves a theorem about RH, and none of it yields a computational speedup.**

---

## 10. Methods, reproduction, and known pitfalls

**Sieving.** Sieve of Eratosthenes over NumPy boolean arrays; 3 001 134 primes below 5 × 10⁷.

**Zeros.** `mpmath.zetazero` at 15 dps. *L*(*s*,χ₄) zeros via the Hurwitz representation
4^(−s)[ζ(s,¼) − ζ(s,¾)], refined by bounded minimisation of |*L*|; verified against the known
first five (6.0209, 10.2437, 12.9881, 16.3426, 18.2919). *L*(*s*,Δ) zeros via
Λ(*s*) = Σ τ(*n*)[(2π*n*)^(−s)Γ(*s*,2π*n*) + (2π*n*)^(s−12)Γ(12−*s*,2π*n*)]; first zero 9.222379
matches the known 9.22237939.

**Modular forms.** Δ and *E*₄ *q*-expansions from the pentagonal number theorem; τ verified
(1, −24, 252, −1472, 4830, −6048). *S*₂₄ via the Miller basis {*E*₄³Δ, Δ²} and *T*₂ diagonalisation;
eigenvalues verified against 540 ± 12√144169.

**Mutual information.** Quantile binning into 40–60 bins, reported against the binary entropy
of the prime density. Chosen for indifference to encoding, so a null result excludes nonlinear
and interaction effects as well as linear ones.

### Two pitfalls that cost real time

**(1) Quadrature, not truncation.** λ_min of the GL₁ Weil form appears stubbornly negative
(−0.00238 at *a* = 2.5) under coarse quadrature. Raising the integration cutoff *T* does **not**
fix it:

| *T* | *N_t* | d*t* | λ_min |
|---|---|---|---|
| 250 | 6 000 | 0.0417 | −0.002378 |
| 500 | 12 000 | 0.0417 | −0.002365 |
| 1 000 | 24 000 | 0.0417 | −0.002360 |

Those rows scale *T* and *N_t* together, so d*t* is **identical** — they vary only the tail.
Holding *T* = 250 and refining the grid:

| *N_t* | d*t* | λ_min |
|---|---|---|
| 6 000 | 0.0417 | −0.00237811 |
| 12 000 | 0.0208 | **−0.00000000** |
| 24 000 | 0.0104 | **−0.00000000** |

The prime sum oscillates at frequencies up to log 148 ≈ 5; d*t* = 0.0417 gives ~30 points per
period and under-integrates by ~2 × 10⁻³. Use midpoint quadrature and check d*t*, not *T*.

**(2) Basis size must scale with the window.** Holding *M* fixed while widening *a* makes λ_min
go negative at the *true* parameters (we saw −0.29, −0.68, −1.30 at weight 16), which looks
like a violation of Weil positivity and is not. Scale *M* with *a* (e.g. 40 → 46 → 52 → 62 for
*a* = 1.8 → 2.5).

**Limitations.** Zero counts (1 000) are small by the standards of the field; prime ranges
(≤ 5 × 10⁷) are modest. Neither affects the conclusions, since all of Parts A–D reproduce
results established at much larger scale, and Odlyzko's work shows GUE agreement *improves*
with height.

---

## Publishing this as a repository

`publish_to_github.sh` creates the GitHub repo and pushes everything in one step:

```bash
./publish_to_github.sh                          # public, default name
./publish_to_github.sh my-repo-name private     # or choose both
```

It needs `git` and the authenticated GitHub CLI (`gh auth login`). If the files arrived flat —
which is what a chat export gives you — the script rebuilds `code/`, `data/` and `figures/`
before committing, so no manual reorganising is needed. It then writes a `.gitignore` and an
MIT `LICENSE` if absent, commits, creates the remote, pushes, and sets topics. A manual
`git remote add` fallback is in a comment at the bottom of the script.

## Running the code

```bash
pip install -r code/requirements.txt
cd code
python partA_embeddings.py    # ~3 min   geometric embeddings (negative)
python partB_bounds.py        # ~2 min   the three bounds
python partC_zeros.py         # ~4 min   zero statistics + trace formula (caches zeros)
python partD_weil_gl1.py      # ~5 min   Weil form as arithmetic detector
python partE_gl2.py           # ~8 min   GL_2 and the m_0 dichotomy
python partF_spectrahedron.py # ~6 min   convex spectrahedron on the integer lattice
python partG_lasserre.py      # ~4 min   GL_2 moment lift (Conjecture 2)
python partH_dual_certificate.py # ~3 min  Lagrange dual certificate
python partI_rankin_selberg.py   # ~2 min  Rankin-Selberg projected-floor control
python make_figures.py        # ~1 min   three figures (run after partC)
```

Every script prints the tables in this README; diff the output against the text.
All randomness is seeded. `code/weil.py` holds the shared machinery — in particular
the GL_2 Archimedean multiplier of 2 lives in exactly one place, `archimedean_symbol`,
because getting it wrong is the easiest way to produce a convincing false result
(see figure 3 and section 6.3 for the evidence that it is derived, not fitted).

The scripts self-check their arithmetic inputs and fail loudly rather than printing
wrong tables: τ(n) against (1, −24, 252, −1472, 4830, −6048), the first zeta zero
against 14.134725, the first L(s,Δ) zero against 9.22237939, and the T₂ eigenvalues
on S₂₄ against 540 ± 12√144169. Two of these caught real errors during development.

### Figures

| file | shows |
|---|---|
| `figures/fig1_spacing.png` | zeta zero spacings against GUE and Poisson |
| `figures/fig2_trace.png` | trace-formula peaks landing on log p and log p^k |
| `figures/fig3_multiplier.png` | λ_min vs Archimedean multiplier at weight 12 |

Figure 3 is the one to look at first in Part E: the two-sided maximum at exactly 2.000
is why the GL₂ normalisation is a derived constant rather than a tuned one.

---

## 11. References

- A. Weil, *Sur les "formules explicites" de la théorie des nombres premiers*, 1952.
- H. Montgomery, *The pair correlation of zeros of the zeta function*, 1973.
- A. Odlyzko, *On the distribution of spacings between zeros of the zeta function*, 1987.
- E. Bombieri, *Remarks on Weil's quadratic functional in the theory of prime numbers I*, 2000.
- A. Connes, *Trace formula in noncommutative geometry and the zeros of the Riemann zeta function*, Selecta Math. 5 (1999).
- M. Berry and J. Keating, *The Riemann zeros and eigenvalue asymptotics*, SIAM Review 41 (1999).
- A. Connes and C. Consani, *Weil positivity and trace formula, the Archimedean place*, Selecta Math. 27 (2021).
- A. Connes and H. Moscovici, *The UV prolate spectrum matches the zeros of zeta*, PNAS 119 (2022).
- A. Connes and W. van Suijlekom, *Quadratic forms, real zeros and echoes of the spectral action*, 2025.
- R. Lemke Oliver and K. Soundararajan, *Unexpected biases in the distribution of consecutive primes*, 2016.
- A. Chirre, V. Pereira Júnior and D. de Laat, *Primes in arithmetic progressions and semidefinite programming*, Math. Comp. 90 (2021).
- J. B. Lasserre, *Global optimization with polynomials and the problem of moments*, SIAM J. Optim. 11 (2001).
- M. Rubinstein and P. Sarnak, *Chebyshev's bias*, Experiment. Math. 3 (1994).

---

## The paper

`Finite-Window-Weil-Positivity.pdf` (source: `paper.tex`) is the formal write-up: seven pages,
with Proposition 1 (Archimedean cushion, proved), Theorem 1 (dual exclusion), and the explicit
refutation of the extreme-point conjecture. It is deliberately narrow about what is claimed — see
its final section, "What this does and does not establish."

## License and contributions

Code and text released for reuse. Corrections — especially to Part E, and especially any
reference showing it is already known — are the most useful contribution.
