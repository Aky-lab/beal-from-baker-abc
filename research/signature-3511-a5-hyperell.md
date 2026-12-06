# Exact hyperelliptic model and sextic root field for the A5 quotient

The [genus-two A5 quotient](signature-3511-nonsplit-a5.md) now has
a verified hyperelliptic equation over
\(k=\mathbf Q(r)\), \(r=\sqrt5+\sqrt{-11}\).
This is an input for a rank upper bound, not a bound itself.

The two rows in [the sextic data](data/signature-3511-a5-sextics.txt)
are the coefficient lists, in ascending powers of the hyperelliptic
coordinate. Each entry \([a,b,c,d]\) means \(a+br+cr^2+dr^3\),
and \(r^4+12r^2+256=0\). The first row is the sextic in the
canonical differential coordinates used by the local logarithms.
The second is an isomorphic model in which the rational cusps
\(C,Q,P\) over \(H=0,1,\infty\) have hyperelliptic coordinates
\(0,1,\infty\), respectively, and \(C=(0,1)\).

## Exact verification

The replay first reconstructs the two plane polynomials \(A,B\)
of the adjoint basis and the canonical sextic \(G\) from the four
places over 181 at precision \(181^{300}\). This is just a means
of finding candidates. The check works in characteristic zero in
the function field of the [monic plane equation](data/signature-3511-a5-equation.txt)
\(F(H,V)=0\). It sets
\[
X=B/A,\qquad
Y=\frac{F_V(A B_H-B A_H)-F_H(A B_V-B A_V)}{A^3}.
\]
It verifies \(Y^2=G(X)\) by exact polynomial remainder, with
denominators cleared. The degree in \(V\) of \(A,B\) is less than
11 and they are not proportional, so \(X\) is nonconstant.
The checked sextic is smooth of genus two, as is the normalized
plane curve. Riemann–Hurwitz in characteristic zero forces this
nonconstant map between the two genus-two curves to have degree
one. Thus the isomorphism does not rely on a numerical match.
The check also computes the exact three cusp coordinates and
verifies the change to the second sextic.

## The degree-24 field

The [root-field certificate](data/signature-3511-a5-sextic-field.txt)
contains \([L(U),e(U),b(U)]\). The replay checks that \(L\) is
irreducible of degree 24, that \(r\mapsto e(\bar U)\) embeds
\(k\), and that \(1620b(\bar U)\) is a root of the canonical
sextic. Separately, the sextic is irreducible over \(k\) by its
[irreducible reduction at one place over 181](signature-3511-a5-at-181.md)
(the leading coefficient is a unit there). The absolute field
discriminant is
\[
2^{24}\,3^4\,5^{12}\,11^{16}.
\]
This gives a much smaller input field for arithmetic descent
than the original plane equation. The
[three-place exclusion conditional on rank four](signature-3511-a5-log-span.md)
still needs a global rank upper bound.

Replay:

```sh
BEAL_A5_EXACT_MODEL=1 gp -fq scripts/signature_3511_a5_log.gp
```
