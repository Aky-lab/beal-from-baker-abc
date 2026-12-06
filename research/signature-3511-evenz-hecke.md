# The (3,5,11) irreducible, even-output sector

**Scope.** With the Frey and level-lowering inputs specified below,
the verified finite Hecke calculation excludes coprime nonzero
solutions of \(X^5+Y^3=Z^{11}\) if \(2\mid Z\) and the Frey
mod-11 representation is irreducible. This proof applies at every
size. It does **not** exclude the reducible cases, or the irreducible
cases with \(Z\) odd, and is not a proof of the full signature.
The subsequent [reducible-sector exclusion](signature-3511-reducible-exclusion.md)
completes the even-output case.

## Arithmetic and source interfaces

We use the governing hypotheses in
[Jaswal, §2.5, Theorems 2.8 and 2.12, and Lemma 2.22](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf),
including the geometric inputs and the conductor analysis at 3 and 5.
Thus an irreducible residual representation from the Frey
Jacobians over \(K=\mathbf Q(\sqrt5)\) must occur at one of the
four levels \((3)^a(\sqrt5)^b\), \(a,b\in\{2,3\}\). We also
use the Jacquet–Langlands identification and the quaternion
arithmetic underlying the
[earlier four-level replay](signature-357-brandt-global-audit.md).
These are mathematical inputs, not claims proved by the new
finite computation. The use of the Frey inputs at the fixed
prime 11 does not assume the source’s prime-uniform Hecke
elimination, which leaves 11 as an exception.

The cusp forms in the characteristic-zero quaternion model lie
in its mass-zero space. A simultaneous eigenvector can be scaled
to integral coefficients with at least one unit coefficient at
the prime over 11. Reduction gives a nonzero simultaneous
eigenvector in the mod-11 mass-zero space. If its coefficients
are in a larger residue field, the same eigenvalues are in
\(\mathbf F_{11}\), since 11 splits in \(K\) and the chosen
Frey component is two-dimensional over \(\mathbf F_{11}\).
Base extension does not change the rank of the simultaneous
linear constraints. All such reduced eigenvectors are included
in the finite filter, even if the mod-11 mass-zero space has
additional Eisenstein congruences.

## Exact trace constraints

For every auxiliary rational \(q\) used other than 2, enumerate
the primitive residue pairs for which \(X^5+Y^3\) is an 11th power.
The model from Jaswal Lemma 2.1 is
\[
V^2=U^6+10XU^3+12YU+5X^2.
\]
For \(q\nmid Z\), count its points directly over \(\mathbf F_q\)
and \(\mathbf F_{q^2}\). Scaling representatives are checked
exactly. This includes the good specializations with \(X=0\)
or \(Y=0\) modulo \(q\); they are not discarded. Newton identities
give the unordered pair of real-multiplication traces at the two
places above a split \(q\). At an inert rational \(q\), apply
Newton identities to the square of rational Frobenius, recovering
the trace over the degree-two residue field without counting
points over \(\mathbf F_{q^4}\). Both orderings of a split pair
are admitted. The two Hecke matrices at split \(q\) are
constructed independently, not inferred by assuming scalar
traces are equal.

When \(q\mid Z\) the parameter reduces to \(t=1\); by the
[node calculation](signature-3511-line-cover.md) the allowable
residual trace at a place \(\mathfrak q\) over \(q\) is
\(\theta_{15}(\mathfrak q)(1+N\mathfrak q)\).
At both places over a split prime the sign is the same because
the product of the two node discriminants is 45, a square in
\(\mathbf F_q\). At an inert rational prime the norm of the
node discriminant is 45, a nonsquare in \(\mathbf F_q\),
so the sign in \(\mathbf F_{q^2}\) is negative. At 2 the source
gives trace 0 if \(X\) is even, −1 if \(Y\) is even, and ±5 if
\(Z\) is even. We include both signs in the last case.

## Replay

The integer Brandt matrices at both places above each split
prime are rebuilt from exact right-ideal data and an explicitly
verified quaternion automorphism. The replay checks completeness
of the local ideal lines, orbit descent, the degrees, weighted
self-adjointness and integer commutativity. It then intersects
simultaneous eigenspaces over \(\mathbf F_{11}\).

| Level \((a,b)\) | Orbit count | Initial dimensions for \(T_2=0,-1,+5,-5\) | Terminal dimensions |
| --- | ---: | --- | --- |
| (2,2) | 46 | 10, 3, 0, 0 | 2, 3, 0, 0 |
| (2,3) | 226 | 40, 8, 4, 4 | 16, 4, 0, 0 |
| (3,2) | 406 | 44, 51, 8, 8 | 4, 8, 0, 0 |
| (3,3) | 2,026 | 136, 106, 48, 48 | 28, 16, 0, 0 |

The auxiliary rational primes are 7, 13, 17, 19, 29, 31, 41,
59, 61, 71 and 79. Neither sign of 5 survives. This is an
exhaustion of finite possibilities required by modularity, not
an enumeration of bounded \(X,Y,Z\). The geometric reducible
profile matches the nodal trace, so these ordinary trace tests
cannot rule it out.

Use Python 3 with NumPy, SciPy, SymPy and python-flint, and a C++17
compiler. The pinned public [companion to Chocian’s paper](https://arxiv.org/abs/2609.26996)
is read as data only. Its SHA-256 is
`ecc39d2944092fc2efbfdd17ffe9861e6c1ca68247b06af80bd7bd4bda166c37`.

```sh
OPENBLAS_NUM_THREADS=1 python scripts/signature_3511_evenz_audit.py \
  PRIMITIVE_357_REPLAY_COMPANION_2026-09-23_V4.zip
```

Do not use Python's `-O`, which disables rejecting checks.
