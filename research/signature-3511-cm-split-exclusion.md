# Exclusion of the split-CM (3,5,11) packets

Under the same Frey and Hilbert level-lowering inputs as the
[previous reductions](signature-3511-output-coprime30.md), every
coprime nonzero solution of \(X^5+Y^3=Z^{11}\) would have a
residual representation congruent to \(J_\infty\) or to one of
the two special parameters \(-1/8,9/8\), in either RM orientation.
In particular, the whole \( \mathbf Q(\zeta_5) \) CM sector
is excluded at every size. The nonsplit-CM and special-parameter
sectors are **not** excluded here. The
[nonsplit frontier](signature-3511-nonsplit-frontier.md)
gives a separate, still-open reduction at 181.

## Exact-conductor packet computation

Use the existing four Hilbert levels \((3)^a(\sqrt5)^b\) and
the same mass-zero quaternion method as in the
[earlier replay](signature-3511-evenz-hecke.md). In addition,
impose both newform conditions at each of 3 and \(\sqrt5\),
not just support on the whole ambient Hecke module.

A point \(v\in\mathbf P^1(\mathcal O/\pi^n)\) corresponds to
the length-\(n\) path of lattices
\(\mathcal O v+\pi^j\mathcal O^2\) for \(0\le j\le n\).
One lower-level degeneracy forgets the last edge, so is just
reduction modulo \(\pi^{n-1}\). The other forgets the first
edge and transports its new starting vertex back to the
standard one. Use the [exact quaternion representatives](data/signature-3511-degeneracy-ideals.txt)
of reduced norms 3 or \(2+\phi=\phi\sqrt5\), respectively.
Their transposed local matrices \(g^{\rm T}\) have precisely
one kernel line each at the relevant residue prime; the replay
checks that all such lines occur. Choose the representative
whose kernel is the first edge direction. Then \(g^{\rm T}\)
sends the first neighboring lattice to \(\pi\mathcal O^2\)
by the determinant and index, and the remaining direction is
\((g^{\rm T}v)/\pi\) in the shorter chart. At the other level
place the same representative acts by an integral unit. This
is the second degeneracy on the two-local-place quaternion
model. Both maps descend on the full unit orbits, as checked
exactly. The replay also checks their integral Hecke
intertwining at the dyadic and inert auxiliary places 2,7
and at both places over 19.

On orbit functions, being orthogonal to both old pullbacks
at a prime means vanishing under their two weighted
pushforwards. Impose all four equations along with mass-zero.
A characteristic-zero newform reduced after primitive integral
scaling satisfies these exact equations modulo 11, whether or
not the mod-11 kernel itself has additional vectors. Thus
this filtering cannot lose a needed eigenpacket.

The [exact-conductor replay](../scripts/signature_3511_exact_level.py)
uses the **unordered** Frey trace pairs at ordinary auxiliary
primes up to 151; it does not use an operator at the
coefficient prime 11. For comparison with known forms it
computes their **ordered** pairs by the real-multiplication
correspondence, independently checking the trace sum and
product from point counts. The trace formula extends to the
integral \(X\ne0\) model \(V^2=U^6+10XU^3+12YU+5X^2\)
by the coordinate scaling in Jaswal Lemma 2.1: the correspondence
polynomial is unchanged with \(Q=X\), and the derivative in
\(N=-uF_z-f'(z)F_u/2\) uses the integral sextic.
The \(z=0\) contribution is still one transverse coincidence:
on the other sign sheet the finite target, if present, has
coordinate \(5X^2/(3Y)\ne0\). The two infinity
contributions remain as in the
[oriented trace calculation](signature-3511-cover-fingerprint.md).
At \(X=0\), when the order-five automorphism \(\tau\) is
rational over the residue field, choose it so that
\(\tau+\tau^{-1}=-E\) by its action on the eigenforms.
The two twisted curve counts give the trace for
\((\tau+\tau^{-1})\operatorname{Frob}\). When the place is
split in \(K\) but not in \(\mathbf Q(\zeta_5)\), both
traces are zero by CM. At inert rational primes the two
traces are equal and computed over the quadratic residue field.

The only joint eigenspaces are as follows, with each listed
label occurring in its two coherent conjugate orientations,
and each eigenspace **one-dimensional**.

| Level \((a,b)\) | Known newforms in the surviving lines |
|---|---|
| (2,2) | \(J_{0,27}\) |
| (2,3) | \(J_{0,1},\,J_{0,3},\,J_{0,9}\) |
| (3,2) | \(J_\infty\) |
| (3,3) | \(J_{-1/8},\,J_{9/8}\) |

The exact levels and modular identities of these forms are the
inputs from
[Jaswal, Lemmas 2.7, 6.11 and 6.19](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf).
The result is stronger than finite trace coincidence: each known
form reduces to a vector on the one-dimensional line, so every
other unramified Hecke operator has the same eigenvalue there.
Equality of the residual semisimplified representations now
follows by Chebotarev and Brauer–Nesbitt.

## The split-CM trace divisor at 41

Consider a congruence to any \(J_{0,c}\) in the table, in either
orientation. At 41 all four have rank-two traces
\(\{0,9\}\bmod11\), as checked above. If \(41\mid Z\), both
traces would be nonzero nodal traces, which is impossible.
Otherwise the first two Weil coefficients must be
\(S=9,\ A_2=0\cdot9+2\cdot41=5\bmod11\).
The [complete residue replay](../scripts/signature_3511_cm_at_41.py)
counts the original sextic for every smooth pair over 41
and its quadratic extension. This profile occurs only when
\(X=0\) modulo 41. Thus \(t=-X^5/Y^3\) reduces to 0.

Put \(M=\mathbf Q(\zeta_5)\). The four forms here have CM
by \(M\), and 11 splits completely in \(M\), so the restriction
to \(G_M\) has two distinct lines over \(\mathbf F_{11}\);
the full group swaps them by irreducibility. They give a
degree-two effective divisor \(D\) over \(K\) on the
[explicit degree-12 line cover](signature-3511-line-model.md),
with the **same \(t\) on both points**. Both local places over
41 split further in \(M/K\).

At \(t=0\) tame inertia has order 5, with two eigenline cusps
and two orbits of length 5. Since \(41\equiv1\bmod5\), the
local Frobenius commutes with inertia. Its determinant is
nonsquare modulo 11. Accordingly, the two eigenline cusps
are individually rational over the residue field and Frobenius
interchanges the two length-5 orbits: diagonal projective
multiplication has odd coordinate in the cyclic group of
order 10 modulo its subgroup of order 5. Thus the two lines
of a candidate reduce to simple cusps.

The two reductions are **different**. In the tame compactified
nonzero-vector cover, over either simple cusp the inertia
orbits on nonzero vectors form a two-element set, on which
scalar multiplication acts through
\(\mathbf F_{11}^{\times}/(\mathbf F_{11}^{\times})^2\).
Reduction is scalar- and Frobenius-equivariant, as in the
[reducible-sector argument](signature-3511-reducible-exclusion.md).
On the two actual lines the Frobenius scalars have different
square classes (their product is 41); two lines reducing to
the same simple cusp would have the same scalar class.
Thus \(D\) reduces to the sum of **both** simple cusps at
each place. Write \(D_0\) for that degree-two divisor over \(K\)
in the fibre \(t=0\).

## Paired-degree-two Chabauty

In either completion at 41 the two simple branches are
analytic in the common local parameter \(t\). The derivative
of the Abel log of \(D-D_0\) is the **sum** of the two
point tangents. Use the independent Jacobian classes from the
[rank-two certificate](signature-3511-line-rank.md) and its
monic quintic differential basis. In the orders
\(\phi\equiv7,35\bmod41\) the
[local log replay](../scripts/signature_3511_cm_pair_log.gp)
gives generator columns \((5,34,20,37)^{\rm T}\) and
\((21,1,14,9)^{\rm T}\) after dividing the logs by 41.
The two independent local degree-two tangents have respective
nonzero blocks \((18,24)^{\rm T}\) and \((40,36)^{\rm T}\).
The determinant of the four columns is 9 modulo 41.
The same checked CRT/Cantor procedure as at 19 computes
the generator logs, now with group orders 2098 and 1796
from the independent good-reduction counts.

If \(D\ne D_0\), divide its paired Abel log by the lowest
power of 41 of its local parameter displacements. The result
reduces to a nonzero vector in the two local tangent blocks
(the higher integrated terms vanish after division). It also
reduces into the generator plane, since the global rank is two
and the normalized generator columns are independent modulo
41, so span a saturated local plane. The determinant makes
these requirements incompatible. Hence \(D=D_0\), which forces
\(t=0\) and contradicts \(X\ne0\).

## Consequences for the remaining cases

The output is also coprime to 11. If \(11\mid Z\), the Frey
Jacobian has nonsplit totally toric reduction at the two
places above 11: the node splitting character there is \(-1\),
by the same nonsquare test in the
[coefficient-prime audit](signature-3511-reducible-at-eleven.md).
Thus its two local semisimplifications are
\(-1\oplus(-1)\chi\), writing \(-1\) for the unramified
quadratic character. Each matched model in the table has good
reduction at 11; comparison of one RM factor gives comparison
of the other by conjugation. By the finite-flat argument from
that audit, the good model would then have
\((S,A_2)=(-2,1)\bmod11\), which the same exact enumeration
rules out. Together with the earlier result, this proves
\(\gcd(Z,330)=1\).

In both remaining levels \(T_2=-1\), hence \(2\mid Y\).
For the \(J_\infty\) congruences, Jaswal Proposition 6.6(b)
gives \(5\mid Y\) and \(3\nmid XZ\). As \(\epsilon_3=3\),
Lemma 6.2(e) gives \(X^5\not\equiv4Y^3\bmod9\) if
\(3\nmid Y\); Lemma 6.18(c) then excludes either orientation
of \(J_\infty\). Thus \(30\mid Y\) in this sector.
For the two special-parameter congruences,
Lemma 6.18(d) gives \(3\mid Y\), and Lemma 6.8 gives
\(5\nmid XYZ\). Thus \(6\mid Y\) there as well.
All these uses are at \(p=11\), within the \(p\ge7\)
ranges of the stated local results.

## Replay

With C++17, PARI/GP, Python, NumPy, SciPy, SymPy and python-flint:

```sh
OPENBLAS_NUM_THREADS=1 python scripts/signature_3511_exact_level.py \
  PRIMITIVE_357_REPLAY_COMPANION_2026-09-23_V4.zip
python scripts/signature_3511_cm_at_41.py
python scripts/signature_3511_model_torsion.py
gp -fq scripts/signature_3511_cm_pair_log.gp
```
