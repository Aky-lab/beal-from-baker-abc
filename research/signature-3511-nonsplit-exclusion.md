# All-size exclusion of the nonsplit-CM packet for (3,5,11)

Under the [Frey and exact-level packet reduction](signature-3511-cm-split-exclusion.md),
there is no primitive nonzero solution of \(X^5+Y^3=Z^{11}\)
whose residual representation is congruent to the nonsplit-CM
surface \(J_\infty\). This is independent of height and covers
both RM orientations. Only the
[two direct ghost congruences](signature-3511-ghost-orientation.md)
remain open in this signature.

The [three-place logarithm certificate](signature-3511-a5-log-span.md)
excluded this packet if the genus-two matching quotient had
Jacobian rank four. We prove that rank here. The proof does not
assume GRH or a class-group computation in the degree-24 field.

## The support of the descent

Put \(k=\mathbf Q(\sqrt5,\sqrt{-11})\), let \(J/k\) be the Jacobian
of the matching quotient, and write \(L/k\) for the degree-six
root field of its [exact sextic](signature-3511-a5-hyperell.md).
Below \(S\) is the set of primes in the respective field over
\(2,3,5,11\).

Outside \(S\) the actual projective line cover extends as
finite étale off the three cusp sections. Indeed the
[Frey family used to define it](signature-3511-line-cover.md)
has sextic \(5u^6-12u^5+10tu^3+t^2\) of discriminant
\(9331200000\,t^8(t-1)^2\). This yields a smooth proper
genus-two family on that open and finite étale 11-torsion
there. The generic projective cover and its splitting cover
are subquotients of this finite étale torsion cover and so
extend on the open. Over \(k\) the geometric splitting group
has order 660. The three cusp sections are disjoint and the
ramification is prime to the residue characteristic outside
\(S\). The [regular-divisor Abhyankar lemma](https://stacks.math.columbia.edu/tag/0EYG)
gives the normalized compactification étale-locally by
\(z^e=s\) for a cusp coordinate \(s\). These charts are smooth
over the base DVR, also for the matching quotient. It follows
that \(J\) has good reduction at each prime outside \(S\).

Use the even-degree \(x-\theta\) map of
[Stoll, §5](https://www.impan.pl/shop/en/publication/transaction/download/product/83397).
Its target is the norm-square part of
\(L^\times/L^{\times2}k^\times\). The compact sextic has rational
points above infinity, and its root field contains the
quadratic extension obtained by adjoining the square root of
\(-r^3/64-r^2/8-3r/16+1/2\), checked exactly ((r=\sqrt5+\sqrt{-11}\)).
This gives injectivity on \(J(k)/2J(k)\) by Lemma 5.1; at any
completion the quadratic extension either remains quadratic
or the polynomial splits into two cubics, so the same
injectivity applies locally. By the good-reduction
valuation criterion (the argument of Lemma 5.9, applied over
the completion), every local valuation outside \(S\) is zero
modulo the diagonal base valuations. The local root algebra
is unramified there by the field discriminant, so these
diagonal valuations can be removed globally: the Minkowski
bound for \(k\) of discriminant 3025 is less than 9.
Every prime below that bound lies over 2 or 5, checked from
the prime degrees at 2, 3, 5 and 7. The \(S\)-class group of \(k\)
is therefore trivial. Multiplying by an element of
\(k^\times\) makes all valuations of a representative even
outside \(S\), and does not change its norm squareclass.

## Unconditional bound on the one missing global dimension

Write \(L(S,2)\) for squareclasses with even valuations outside
\(S\). In its usual exact sequence the quotient by the
\(S\)-unit squareclasses is \(\mathrm{Cl}_S(L)[2]\).
It suffices to show that this quotient has dimension **at most
one**, not that the class group is exactly the one suggested
by a numerical computation.

Otherwise class field theory gives an everywhere unramified
degree-four extension of \(L\) splitting all its primes in
\(S\). Its absolute degree is 96, it is totally complex, and it
has the same root discriminant as \(L\):
\(d_0=2\,3^{1/6}\,5^{1/2}\,11^{2/3}\).
The list of norms in \(S\), with multiplicities, is
64 (twice), 9 (six times), 81 (twice), 25 (twice), 625 (twice), and 11 (eight times).
Each prime gives four
primes of that norm in the hypothetical extension.

Apply [Poitou's explicit formula, as stated by Miller, §4–5](https://www.impan.pl/shop/publication/transaction/download/product/83125)
with \(F(x)=\exp(-(x/8)^2)/\cosh(x/2)\).
The zero term is nonnegative without GRH for this test
function. The archimedean integral equals
\[
\log2+\int_0^\infty\frac{1-e^{-(x/8)^2}}{\sinh x}\,dx
\le \log2+\frac{7\zeta(3)}{128}.
\]
Here the first term follows by first substituting
\(u=x/2\), then \(v=\cosh u\); the inequality uses
\(1-e^{-a}\le a\) and the geometric series for \(1/\sinh x\).
Keep only the first two positive prime-power terms for the
specified primes. The [ball replay](../scripts/signature_3511_a5_sclass_bound.py)
then gives \(\log d_0>3.299\) as a necessary lower bound,
whereas \(\log d_0<3.280\). This rules out the degree-96 field,
as required.

## The finite local descent

The [PARI/GP replay](../scripts/signature_3511_a5_rank.gp)
uses candidate generators only after checking their ideals
are supported on \(S\) and certifying squareclass independence
using exact local coordinates at 2 and 3. Their counts, 10
over \(k\) and 34 over \(L\), are the full \(S\)-unit
squareclass dimensions by the unit theorem. Thus no
unverified class or unit computation is needed.
It computes the norm via the relative multiplication
determinant, and checks the exact coordinates of the norm
and base embedding. The norm rank is 7 and the embedded
base group has rank 9.

At each of the eight places of \(k\) in \(S\), the local image
is generated by the cusp differences from the good global
model: \(C-P,A-P,B-P,D_0-2P,Q-P\). With \(P\) at hyperelliptic
infinity, the evaluations are \(x(P_i)-\theta\) for individual
finite cusps, and the monic quadratic of the two simple cusp
abscissas evaluated at \(\theta\) for \(D_0\).
The latter abscissas are evaluated on the two normalized
branches using their node slopes. To see that these actual
local classes span, compare the computed dimensions
\([4,4,2,2,1,1,2,2]\) with
\(\dim J(k_v)/2J(k_v)=\dim J(k_v)[2]+2[k_v:\mathbf Q_2]\)
at dyadic places, omitting the last term at odd places.
The 2-torsion dimensions are obtained from the local factor
degrees by Stoll, Lemma 5.7. The local squareclass coordinates
use the valuation plus even-order residue-unit coordinates
modulo \(\mathfrak p^{2e+1}\) for residue characteristic 2,
and modulo \(\mathfrak p\) for odd characteristic.

The norm and all local restrictions together have rank 21
on the 34 unit squareclasses. After removing the rank-nine
base image, the unit-supported part has dimension \(34-21-9=4\).
The possible extra \(S\)-class squareclass contributes at most
one further dimension, so the full descent yields rank at
most five. The [incidence endomorphism](signature-3511-a5-incidence.md)
forces even rank; and the [cusp logarithms](signature-3511-a5-log-span.md)
prove rank at least four. Thus the rank is exactly four.
The three-place certificate now applies unconditionally
with respect to rank, ruling out the entire nonsplit-CM branch.
As in the earlier reductions, the Frey and level-lowering
inputs are external to the Lean core.

Replay (all three final PASS results are required):

```sh
python scripts/signature_3511_a5_sclass_bound.py
BEAL_A5_EXACT_MODEL=1 BEAL_A5_DESCENT=1 gp -fq scripts/signature_3511_a5_log.gp
gp -fq scripts/signature_3511_a5_log.gp
```
