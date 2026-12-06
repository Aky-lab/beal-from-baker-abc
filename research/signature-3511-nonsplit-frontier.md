# Nonsplit-CM reduction to the 33-twist at 181

This note records the intermediate reduction. The branch is now [excluded at every size](signature-3511-nonsplit-exclusion.md).

**This branch remains open.** This note gives an explicit local
test and an unconditional rank interval \([1,2]\) for its
Jacobian input. If the rank is 1, the displayed logarithm
test excludes the entire \(J_\infty\) congruence case. In rank
2, a second independent global divisor class and a further
logarithm test are still needed. No solution heights are tested.

As in the [exact-conductor reduction](signature-3511-cm-split-exclusion.md),
take \(K=\mathbf Q(\sqrt5)\) and the genus-two degree-12 line
curve \(D_4\), whose points record a line in one mod-11 RM plane.
The conjugate orientation can be handled with \(D_7\), or with
the comparison described below. Suppose the residual Frobenius
representation of a nonzero primitive solution is congruent
to a plane of \(J_\infty=\operatorname{Jac}(U^6+10U^3+5)\).
For such a solution \(X,Y,Z\) are nonzero and pairwise coprime.

## The degree-six partition

The CM field for \(J_\infty\) is \(K(\sqrt{-3})\) (Jaswal,
Lemma 6.19 and Proposition 6.6). It gives a projective action
by the normalizer of a nonsplit Cartan of order 12 on the
12 lines. That Cartan acts regularly and its index-two
subgroup gives two groups of six. For multiplication by
\(a\in\mathbf F_{121}^{\times}\) the action on the two groups
has sign the squareclass of \(\det(a)=N(a)\). For the
field involution \(a\mapsto a^{11}\) the sign on the two
groups is \(+1\), whereas its determinant is \(-1\).
Consequently the character of the partition is the product
of the determinant squareclass and the CM quadratic
character. The fixed field of its kernel is
\(L=K(\sqrt{33})\), since the squareclass of the mod-11
cyclotomic determinant cuts out \(K(\sqrt{-11})\).

The two groups therefore give conjugate degree-six
divisors \(D,D^\sigma\) on \(D_4\) defined over \(L\),
with sum the full fibre of \(t=-X^5/Y^3\).
At \(t=\infty\), the cube-root chart
\(Y'^3=-1/t,\ X'=1\) gives smooth reduction to \(J_\infty\).
The order-three action in this chart identifies the four
boundary cusps with the order-three orbits on the 12 lines.
It lies in the Cartan's index-two subgroup. The two groups
of six now give \(D_0,D_0^\sigma\), with each \(D_0\) three
times the sum of two different cusps. The quartic \(R\)
in the [exact model](signature-3511-line-model.md) factors
over \(L\) into the two quadratic polynomials, as checked
by the [cusp replay](../scripts/signature_3511_nonsplit_cusp.gp).
The equality of the two total-fibre divisor classes implies
that \([D-D_0]\) is anti-invariant under \(\sigma\); it is a
\(K\)-point of the quadratic twist \(J^{(33)}\) of the
Jacobian of \(D_4\).

## Consistent local comparison at 181

The rational prime 181 splits in \(K\), in \(L\), and in
\(K(\sqrt{-3})\). Both traces of \(J_\infty\) at 181 are zero
modulo 11. Their determinant \(181\) is a square modulo 11;
a trace-zero Frobenius consequently has irreducible
characteristic polynomial modulo 11, since \(-1\) is
nonsquare. The [exact residue replay](../scripts/signature_3511_nonsplit_at_181.py)
counts all admissible smooth reducing families up to the
verified weighted scaling and shows that this joint profile
requires \(Y=0\) modulo 181 and a cubic-residue \(X\).
The nodal case is impossible because both nodal traces
are nonzero. Thus \(X\) is a unit cube locally at 181 and
\(s=1/t\) belongs to \(181\mathbf Z_{181}\).

At each of the two completions of \(K\), scale \(X\) to 1
by its cube root. Prime-to-181 torsion specialization of
the resulting smooth Jacobian gives a local symplectic
identification with the corresponding RM plane of \(J_\infty\).
In the cube-root chart, specialization on the compactified
line curve then sends each cluster of three lines to its
order-three orbit cusp. If the congruence uses the opposite
RM plane, a local automorphism of \(J_\infty\) switches
planes: its curve formula is
\[
 (u,v)\longmapsto(c/u,\sqrt5\,v/u^3),\qquad c^3=5.
\]
Such \(c\) exists locally at 181. The formula interchanges the
two RM eigenforms and respects the principal polarization;
it normalizes the order-three orbit action.

Compare these local identifications with a fixed global
linear isomorphism of the residual representations. The
difference centralizes the same linear, irreducible
Frobenius, so belongs to the nonsplit Cartan. Its action
on the two groups of six is its determinant squareclass.
Since both local comparisons preserve the Weil pairing,
this squareclass is the inverse of the global isomorphism's
single Weil-pairing multiplier, and is the same at both
places. Thus one can label \(D\) (swapping globally with
\(D^\sigma\) if necessary) so that in both selected
completions of \(L\) over 181 it reduces to the same \(D_0\).
They are selected here by \(\sqrt{33}\equiv24\bmod181\)
at each of \(\phi\equiv14,168\).

## Rank and local logarithms

The twist has precisely one dimension of 2-torsion, since
the quadratic sign acts trivially on 2-torsion and the
[original torsion calculation](signature-3511-line-model.md)
gives that dimension. The
[rank replay](../scripts/signature_3511_nonsplit_rank33.gp)
uses the same 15-dimensional space of \(S\)-unit classes
and Hilbert pairing as the [original rank calculation](signature-3511-line-rank.md);
twisting by 33 adds no new primes to \(S\).
Eleven constraints are from rational local points on
\(V^2=33f(x)\). The twelfth is the norm of the two evaluations
at a point in a quadratic extension of \(K_2\):
\[
 h^2=-7-4\phi,\qquad x=3+56\phi+(-61-10\phi)h .
\]
The code checks local squareness, and the row is the Hilbert
pairing with the norms of \(x-\eta\) and \(x-r_{\rm lin}\),
where \(\eta,r_{\rm lin}\) are the quartic and linear roots
in the odd model. The twelve rows have rank 12, giving
\(\operatorname{rank}J^{(33)}(K)\le2\).

The difference \(G\) of the two degree-two cusp sums
(without multiplicities three) is a \(K\)-point on this
twist. The [checked logarithm replay](../scripts/signature_3511_nonsplit_log181.gp)
gives its normalized paired log
\[
 (147,148,25,147)^{\rm T}\pmod {181}.
\]
It is nonzero, so \(G\) has infinite order. The same replay
gives the common-\(s\) tangent
\[
 (41,63,66,159)^{\rm T}\pmod {181}.
\]
For this derivative, at a cusp take \(z=x-x_0\), so
\(s=z^3d(z)\) with \(d(0)\) a unit. Sum the tiny integrals
over the three points above \(s\). Lagrange inversion gives
the coefficient of \(s\) in this sum as
\([z^2](\omega(z)/d(z))\), where the differential is
\(\omega(z)\,dz\). Sum this again over the two cusps of
the selected divisor. This also shows that the higher
coefficient of \(s^m\) has denominator dividing \(m\),
so all higher terms vanish modulo 181 upon dividing by a
nonzero \(s\in181\mathbf Z_{181}\).

The displayed columns are independent. Therefore, if the
rank is 1, any putative \(D\ne D_0\) would have its log
in the line spanned by \(G\), but division by the common
rational \(s\) would give the second column modulo 181.
This is impossible. The rank-two case is not decided.


## Why a higher 2-descent rank shortcut does not work

The **2-infinity Selmer corank** of the 33-twist is exactly 2.
This does not by itself prove Mordell–Weil rank 2.
The local quadratic norm-cokernel dimensions for \(L/K\) at
\(3,5,11\;(\phi=4),11\;(\phi=8)\) are \(1,1,0,2\),
respectively. All other terms vanish: \(L/K\) splits at
the real and dyadic places, and elsewhere the extension,
if not split, is unramified with good reduction. In the latter
case the norm is surjective, by the finite-field norm on
the special fibre and surjectivity on the formal group at odd
residue characteristic. Both curves have a rational point
at infinity in their odd models, hence no local deficiencies.

Here are the details of the norm-index calculation. The image of
the norm modulo 2 in the original local Kummer image \(W\) is
\(W\cap W_{33}\), where \(W_{33}\) is the twist Kummer image
in the same \(H^1(K_v,J[2])\). In fact if halves on the two models
have equal Kummer cocycles (choose the halves up to 2-torsion),
regard both halves in \(J\) over an algebraic closure. Their sum
is fixed over \(L_v\), and the nontrivial automorphism sends the
sum to their difference; its norm is the original point.
Conversely for \(T\in J(L_v)\), choose a half \(S\) and a lift
\(\sigma\) of the quadratic automorphism. The halves
\(S+\sigma S\) and \(S-\sigma S\) of the norm and antinorm
have equal cocycles, since negation acts trivially on
\(J[2]\) and \(2S\) is fixed by the subgroup over \(L_v\).
Self-duality of the two Kummer images for the local Tate
pairing now gives the norm-cokernel dimension as the rank
of the pairing between bases of \(W\) and \(W_{33}\).

Write \(f(x)=A\prod_	heta(x-	heta)\) in the unscaled quintic
coordinate, with \(A=57834\phi-93798\). On the full degree-five
étale algebra the Kummer evaluations at an original point \(u\)
and a twisted point \(v\) are \(a=A(u-	heta)\) and \(33b\)
with \(b=A(v-	heta)\), respectively. Use the product of the
Hilbert symbols over the factors of the algebra. The factor
\((a,33)\) has product 1 because \(N(a)\) is square.
For \(u
e v), use
\((a,b)=(a,b-a)(b,a-b)\), the Steinberg relation.
By the norm projection formula and the squareclass
\(N(b)=33\), the cross pairing reduces to
\((33,A(u-v))_{K_v}\). This extends to a twisted
Weierstrass abscissa \(v\) by local continuity.

The [norm-index replay](../scripts/signature_3511_nonsplit_norm33.gp)
checks the local factor counts and the following cross matrices
(entries are Hilbert-symbol bits), using the \((u,v)\) lists of the
original and twisted rank replays in their given order:
\[
 egin{pmatrix}1&1\\0&0\end{pmatrix},\quad
 egin{pmatrix}0&0\\1&1\end{pmatrix},\quad
 (0),\quad
 egin{pmatrix}1&0&1\\0&0&1\\0&0&0\end{pmatrix}.
\]
At the odd places the local Kummer dimension equals the number
of quartic factors in addition to the known linear factor; these
counts are \(2,2,1,3\). All witnesses in the two rank replays
are independent place by place, by independence of their
pairing rows. The missing third twist witness at
\(\phi=8mod11\) is the rational Weierstrass point
\(v=(\phi+1)/6\). The replay checks independence there
using the valuation parity at each of the two linear quartic
roots and the unit squareclass at the integral one.

Apply [Morgan, Theorem 2.1](https://arxiv.org/pdf/1504.01960)
(the norm parity formula, not the semistable root-number
comparison). Thus the Selmer corank over \(L\) is even.
Restriction of scalars is \(K\)-isogenous to the product of
the original Jacobian and its 33-twist, so its corank is
the sum of their coranks. The original corank is 2 by its
rank and Selmer bound. The twist has corank at least 1
by \(G\) and at most 2 by the 2-Selmer bound, hence exactly 2.
In particular its 2-Selmer dimension is 3, and the
2-primary Shafarevich–Tate group has no nonzero quotient
by its maximal divisible subgroup. If the Mordell–Weil rank
is 1, that group contains a copy of
\(\mathbf Q_2/\mathbf Z_2\); if it is 2, there is a second
independent rational divisor. Either way every 2-Selmer
class lifts to each \(2^n\)-Selmer group. Higher descent
can help construct a rational divisor on a covering, but it
cannot remove the extra class by showing failure to lift.

## Replay

```sh
python scripts/signature_3511_nonsplit_at_181.py
python scripts/signature_3511_model_torsion.py
gp -fq scripts/signature_3511_model_rank.gp
gp -fq scripts/signature_3511_nonsplit_rank33.gp
gp -fq scripts/signature_3511_nonsplit_norm33.gp
gp -fq scripts/signature_3511_nonsplit_cusp.gp
gp -fq scripts/signature_3511_nonsplit_log181.gp
```
