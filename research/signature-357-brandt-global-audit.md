# Independent (3,5,7) Brandt replay at all four levels

This reproduces the residual Hecke arithmetic in
[Chocian, §6.2](https://arxiv.org/html/2609.26996v1#S6.SS2), including the
effect of repairing the filter at 131. It extends the
[level-(2,2) audit](signature-357-brandt22-audit.md). It is an exact
computational check, not a proof of all the arithmetic-geometric
inputs to the preprint, and not a Lean formalization of the signature.

## Inputs and replay

The pinned public companion archive is used as data. The independent
script verifies the 1,801 right ideals at 20 primes, reconstructs
each local action, and builds all 20 integer Brandt matrices at each
level. At the larger exponents the coefficient rings are
`O_K/(27)` and `O_K/(sqrt(5)^3)`. The latter is represented by
`a+b*t` with `a mod 25`, `b mod 5`, and `t^2=5`. Normalized
projective charts have sizes 90 or 810 at 3 and 30 or 150 at 5.

For each level and operator, descent is checked on every lift of
every unit orbit, not just on one representative. The integer
operators have the expected degrees, are self-adjoint for the
orbit-size weights, and all 190 pairs commute. Kernel intersections
are computed exactly over F7. The original filter run is compared
with the companion logs; the corrected run uses T^49−T at 131.
The 18 filters themselves were checked separately against the
[Frey trace data](signature-357-local-filter-audit.md).

The script checks that the decomposition accounts for the whole
mass-zero intersection and that each block is acted on either by
scalars or through a single quadratic field algebra, including
blocks with multiplicity. It compares counts with multiplicity,
not just a set of unrelated characteristic-polynomial profiles.

## Results

| Level | Raw orbits | Old cusp dimension | Repaired cusp dimension | Repaired packets | T₂ = −1 | T₂ = 0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (2,2) | 46 | 8 | 8 | 4 | 1 | 2 |
| (2,3) | 226 | 38 | 38 | 14 | 2 | 10 |
| (3,2) | 406 | 27 | 28 | 12 | 2 | 3 |
| (3,3) | 2,026 | 96 | 98 | 24 | 5 | 11 |

The repair is necessary in the actual modules, not just in the
local trace set. It restores a rational eigensystem with
`T₁₃₁=1, T₂=0, T₂₉=5` modulo 7, of multiplicity one at (3,2)
and two at (3,3). All twenty scalar eigenvalues of the restored
block agree across these two levels. The old filter skipped this
case; the repaired calculation retains it under the T₂ test,
then excludes it at 29 with T+2. No old packet profile is lost.

Across the **36** retained level-and-branch occurrences the exact
terminal profiles are `T, T², T+2, T²+5T+2, T²+3T+4` over F7.
The separately checked prime-29 comparison includes all five,
plus T−2 for the reducible-character comparison. The replay does
not establish the reducible-character classification.

The archive chooses w=24 at 29, whereas the manuscript's named
prime with sqrt(5)=11 has w=6. The program independently checks
that the semilinear involution w↦1−w, i↦−i, j↦−ij, ij↦−j
preserves the maximal order and carries the full set of norm-29
neighbours to that conjugate prime. We compute the matrices for
the archive's choices; we do not separately diagonalize matrices
for the other split-prime choices. The terminal curve quadratic
already contains the two real-multiplication trace values.

Remaining external inputs include the exceptional-field premise,
the Frey-to-Hecke theorems, and the other descent sectors. The audit validates the finite operator/packet part of
the exceptional-septic argument, not the entire proof of (3,5,7).

## Reproducibility

Use Python 3 with NumPy, SciPy, SymPy and python-flint (tested with
2.3.5, 1.17.0, 1.14.0, and 0.9.0 respectively):

```sh
OPENBLAS_NUM_THREADS=1 python scripts/signature_357_brandt_higher_audit.py COMPANION.zip 22 23 32 33
```

The replay does not run any program from the companion. The Lean
build and the separate kernel audit of
[the terminal resultants](signature-357-prime29-audit.md) still pass;
the operator replay adds no Lean declarations.
