# Exact Mordell–Weil rank of the (3,5,11) line-cover Jacobian

For the two conjugate genus-two models in the
[model note](signature-3511-line-model.md), the Jacobian over
\(K=\mathbf Q(\sqrt5)\) has **rank 2** and torsion \(\mathbf Z/2\).
This is a rank certificate, not a rational-point computation.
In particular, ordinary one-place Chabauty in genus two cannot
be justified by a rank strictly below the genus. Working over
both completions at a split rational prime, or using a
restriction-of-scalars or Mordell–Weil sieve, is a different
possibility.

## Exact upper bound by 2-descent

Write \(\phi=(1+\sqrt5)/2\), and \(W^2=F(u)\) for the sextic
of the model note. Use the rational Weierstrass point at
\(u_0=\phi-5\) as base point. The change \(u=u_0+1/x\),
\(V=x^3W\) gives \(V^2=f(x)\) of degree 5. With leading
coefficient \(A\), put \(X=Ax,\ Y=A^2V\) to make the quintic
monic. The quintic factors as a linear polynomial with root
\(r=(1+\phi)/6\) (in coordinate \(x\)) and an irreducible quartic.
Write \(\eta\) for a root of that quartic in \(L\).
The replay certifies class number 1 for \(L\) unconditionally
with PARI's \(\mathrm{bnfcertify}\). Its absolute polynomial
after reduction is
\[
 z^8-4z^7+10z^6-10z^5-3z^4+2z^3+2z^2+12z-9 .
\]

In the odd-degree [hyperelliptic 2-descent](https://doi.org/10.4064/aa98-3-4)
over \(K\), the Kummer map takes a point \(X_0\) to the class of
\(X_0-\theta\) in the étale algebra \(K\times L\), where
\(\theta=(Ar,A\eta)\). Its norm to \(K\) is a square.
More intrinsically \(J[2]\) is the even-subset module of the five
finite Weierstrass points, identifying \(H^1(K,J[2])\) with the
norm kernel of squareclasses. Since the first factor is \(K\),
an element of the norm kernel is uniquely determined by its
\(L\)-coordinate \(b\); its \(K\)-coordinate is \(N_{L/K}(b)\) in
squareclasses. Away from 2, 3, 5 and 11 the monic model has good
reduction, as checked by the leading coefficient and discriminant
factorizations. Multiplication by 2 on the good Jacobian is
étale there, so the Kummer classes are unramified. Consequently,
all valuations of \(b\) outside the primes above 2, 3, 5 and 11
are even. Class number 1 reduces this to a 15-dimensional space
of \(S\)-unit squareclasses: nine prime generators, five units
and the class of \(-1\).

At a place \(v\), the local Kummer image is self-orthogonal for
the Tate pairing using the Weil pairing on \(J[2]\). The latter
is the dot product on even subsets: in the étale algebra the
pairing is the product of Hilbert symbols over its factors.
For each actual local point at \(x=x_0\) with \(V\ne0\) and
nonzero Kummer coordinates, the necessary pairing equation on
\(b\) is therefore
\[
 \prod_{w\mid v}\bigl(b,(x_0-\eta)(x_0-r)\bigr)_{L_w}=1 .
\]
Indeed the contribution of \(N_{L/K}(b)\) at the linear factor
can be moved to the places \(w\) by the norm projection formula;
the two factors of \(A\) give a square. Only this necessary
pairing test is used; there is no assumption that the sampled
points span an entire local image.

The [PARI replay](../scripts/signature_3511_model_rank.gp)
checks twelve local points through exact local squareness
and evaluates their Hilbert-symbol rows on a full \(S\)-unit basis.
The binary matrix has rank 12, so \(\dim J(K)/2J(K)\le3\).
The previously certified 2-torsion gives rank at most 2.

## Independent lower bound

Take the divisor classes based at the Weierstrass infinity of
the monic quintic for these two points on the sextic:
\[
 P=(\infty,W/u^3=+4),\qquad
 Q=\left(\frac{-16+5\phi}{2},\frac{14040-8640\phi}{8}\right).
\]
In the finite Jacobians at the split places below, let \(N\) be
the group order. It is divisible by 5 exactly once, so
multiplication by \(N/5\) projects nontrivially onto the cyclic
5-primary subgroup. Normalize the first projected class to 1
in each subgroup. The two projected classes are:

| place | \(N\) | \(P\) | \(Q\) |
|---|---:|---:|---:|
| \(19,\ \phi\equiv15\) | 480 | 1 | 2 |
| \(79,\ \phi\equiv50\) | 5010 | 1 | 3 |

The [point-count replay](../scripts/signature_3511_model_torsion.py)
verifies both group orders by counting over the residue field and
its quadratic extension. The PARI replay verifies the two
projections by Cantor arithmetic in the finite Jacobians.
The two columns are independent modulo 5 in the paired reduction.
Since there is no rational 5-torsion, this proves rank at least 2.

## Replay

From the repository root, with Python/SymPy and PARI/GP:

```sh
python scripts/signature_3511_model_torsion.py
gp -fq scripts/signature_3511_model_rank.gp
```
