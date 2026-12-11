# Contributing

The most useful contribution is a reference showing that Part E is already known.

Parts A–D are deliberately framed as independent replication of established results
(Weyl, Montgomery, Odlyzko, Riemann–von Mangoldt, Connes–Consani). If any of those
sections misattributes a result or reproduces it incorrectly, please open an issue.

Part E — the claim that finite-window Weil positivity constrains Satake parameters
iff the Archimedean form is indefinite (m₀ < 0), with Ramanujan's Δ as the unique
indefinite level-1 cusp form — is the only part we have not found in the literature.
"We have not found it" is weak evidence. Before building on it, search for:

- *indefinite Archimedean* / *Archimedean cushion*
- *Weil positivity higher weight*
- *Satake parameter recovery* / *inverse Satake*

If you find prior work, that is the single most valuable thing you can send.

## Checks before a PR

- Scripts must still print the tables in README.md. Diff output against the text.
- Keep seeds fixed. The blind-recovery counts are stochastic and meaningless without them.
- Do not loosen the arithmetic assertions in the scripts.
- Two pitfalls are documented in README section 8 (quadrature step size, basis scaling
  with window). Both produced convincing wrong answers during development. Please do not
  reintroduce either.

## Style

No physics metaphor. λ_min < 0 is a quadratic form failing positivity — not a tachyon,
not a unitarity violation, not an instability. The vocabulary makes claims sound larger
than they are and is the first thing a referee would strip.
