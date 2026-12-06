# The (3,5,11) output is coprime to 30

Under the same Frey and Hilbert level-lowering inputs as the
[even-output calculation](signature-3511-evenz-hecke.md), every
coprime nonzero solution of \(X^5+Y^3=Z^{11}\) has
\(\gcd(Z,30)=1\). This adds an all-size exclusion for odd \(Z\)
divisible by 3 or 5 to the existing even-output result. It does
**not** exclude odd \(Z\) coprime to 15. See the later
[exact-conductor and split-CM result](signature-3511-cm-split-exclusion.md)
for a further reduction of the latter sector.

## The weight-two lift has a lower-level quadratic twist

Let \(K=\mathbf Q(\sqrt5)\). By
[Jaswal, Proposition 6.4 and Lemmas 6.2(b), 6.3(b)](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf),
an odd \(Z\) gives an absolutely irreducible residual Frey
representation. At a place over \(\ell=3\) or 5 dividing \(Z\),
the local representation is a ramified quadratic twist of
a totally toric representation. Its scalar on inertia is the
nontrivial tame quadratic character. The
[two monodromy pairings](signature-3511-reducible-at-eleven.md#both-bad-primes-ramify-in-the-projective-extension)
in the corresponding local computations depend only on
\(\ell\mid Z\), not on global reducibility. In particular, each
of these places has a nonzero residual unipotent after the
scalar is removed, because the relevant loop lengths are
units modulo 11. The Artin conductor exponent of the untwisted
local representation is then exactly 1.

Start with the Hilbert newform from the existing
[weight-two level-lowering input](https://arxiv.org/abs/2512.17845),
Theorem 7.8, at exponents \(2,3\) at the two bad places.
Its local weight-two Galois representation at a selected
place over \(\ell=3\) or 5 must itself have nonzero monodromy.
Here is why this follows at the coefficient prime 11:

1. Wild inertia is trivial in the residual representation.
   It is also trivial in the lift: its image would be a
   pro-\(\ell\) group in the pro-11 kernel of reduction.
2. If the lift had zero monodromy, the remaining inertia
   image would be finite cyclic. It would have order divisible
   by 11, since the reduction contains a nontrivial unipotent.
   An element of order 11 would then have distinct eigenvalues
   \(\zeta,\zeta^{-1}\) of order 11 (the determinant is
   unramified). Arithmetic Frobenius acts on tame inertia
   by the residue norm \(n=9\) or 5, and would preserve
   this pair. That requires \(n\equiv \pm1\bmod {11}\),
   false at both places.

By local–global compatibility away from 11, the lift therefore
has special local type, with scalar inertia. The scalar
character on inertia is quadratic because the determinant
is unramified, and reduction identifies it with the nontrivial
quadratic character already present in the Frey representation
(\(11\ne2\)). Its scalar can be removed by an actual twist of
the supplied characteristic-zero form; no second level-lowering
step is needed.

Use the quadratic character of \(K(\sqrt{-3})/K\) if \(3\mid Z\),
and that of \(\mathbf Q(\zeta_5)/K\) if \(5\mid Z\). Each is
ramified at its respective finite bad place only, and there
restricts to the unique nontrivial tame quadratic character.
If both primes divide \(Z\), use the product. After twisting,
selected places have conductor exponent 1, since they still
have nonzero monodromy but trivial scalar inertia. The
conductor at the other finite places is unchanged. The
automorphic twist preserves parallel weight 2 and trivial
central character. Hence the possible levels
\((3)^a(\sqrt5)^b\) of the twisted form are contained in
\[
 (a,b)\in\{(1,1),(1,2),(1,3),(2,1),(3,1)\}.
\]
Using only untwisted levels would miss this smaller-space test.

## Exact trace elimination

If \(n\) is the norm of an auxiliary place, the two quadratic
values are determined by \(n\bmod 3\) and \(n\bmod 5\),
respectively: \(1\) gives \(+1\) for each; the other allowed
values \(2\) modulo 3 or \(4\) modulo 5 give \(-1\).
At the dyadic place the input traces before twisting are
\(0,-1\), since \(Z\) is odd. At all other auxiliary places
we use the same ordinary trace pairs, including endpoint and
nodal fibres, as in the even-output calculation. Each trace
pair gets multiplied by the applicable twist sign. We do
not use Frobenius at 11 and do not require an orientation
of trace pairs at split primes.

The exact paired Brandt computation tests \(q=7,13,17,19,29,31,41\)
after the \(T_2\) test. As in the earlier calculation, mass-zero
takes the cuspidal eigensystems into account, and simultaneous
intersections over \(\mathbf F_{11}\) keep every required
residual eigenvector, including ones originating in larger
coefficient fields. The actual intermediate dimensions are:

| \((a,b)\) | Orbits | Initial dimensions at \(0,-1\) before trace-sign change | After 7,13,17,19,29,31,41 |
|---|---:|---:|---|
| (1,1) | 2 | (0,0) | 0,0,0,0,0,0,0 |
| (1,2) | 6 | (2,0) | 2,2,1,0,0,0,0 |
| (1,3) | 26 | (8,0) | 8,8,6,4,4,4,0 |
| (2,1) | 10 | (0,0) | 0,0,0,0,0,0,0 |
| (3,1) | 82 | (4,2) | 6,6,6,0,0,0,0 |

Here \(0,-1\) label the untwisted possible dyadic traces;
the dimensions are calculated in the **twisted** spaces.
No eigenvector survives. This finite modular obstruction is
independent of the size of \(X,Y,Z\).

The [rejecting replay](../scripts/signature_3511_twisted_output.py)
uses the same pinned public right-ideal data as the even-output audit,
with local projective charts for level exponent 1 added. It checks
the ideal lines, orbit descent, weighted self-adjointness and
integer commutation of the Hecke matrices.

```sh
OPENBLAS_NUM_THREADS=1 python scripts/signature_3511_twisted_output.py \
  PRIMITIVE_357_REPLAY_COMPANION_2026-09-23_V4.zip
```
