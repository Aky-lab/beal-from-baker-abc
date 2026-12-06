# Smooth reduction, cusp tangent, and torsion of the A5 quotient

The [degree-eleven quotient](signature-3511-nonsplit-a5.md) in the
nonsplit-CM branch has good reduction at all four places over 181.
The Abel–Jacobi map on the common-parameter two-cusp disc has
**nonzero tangent** at every one of them, and the Jacobian over
\(k=\mathbf Q(\sqrt5,\sqrt{-11})\) has **trivial torsion**. These
checks do not give a rank bound or exclude the nonsplit-CM branch.

## Normalize the reduction of the plane equation

Write \(F(H,V)\) for the [monic matching equation](data/signature-3511-a5-equation.txt).
At 181 there are four residue values \(25,79,102,156\) of
\(r=\sqrt5+\sqrt{-11}\). The following checks hold at each:

* The top weighted edge, with weights \((11,13)\) on \(H,V\), is
  \(V^{11}-cH^{13}\) with \(c\ne0\). Over the geometric residue
  field, every root above \(H=\infty\) has valuation \(-13/11\).
  The denominator forces degree at least 11 over its Laurent
  series field, giving geometric irreducibility and a unique
  point with ramification index 11.
* The resultant against \(F_V\) has degree 130, with factors of
  multiplicity 8 at \(H=0,1\); its remaining factors all have
  multiplicity 2 and sum to degree 57 before squaring. The degree
  bound follows from all eleven roots having growth \(H^{13/11}\).
  At each of the 57 remaining geometric parameter values, the
  common root of \(F,F_V\) is unique, with quadratic tangent cone
  having distinct and nonvertical slopes. It is an ordinary node
  and its two normalized branches are unramified over \(H\).
* At \(H=0\) the two multiple roots are smooth with ramification
  index 5. At \(H=1\) the three triple roots are smooth with index
  3. The remaining two simple cusps over \(H=1\) coincide in this
  plane equation. Their common point is an ordinary node with
  two nonvertical slopes exchanged by Frobenius.

Thus the normalized special fibre is geometrically integral of
genus two by tame Riemann–Hurwitz, just as the generic fibre.
The projective plane equation is flat, with reduced geometric
fibres of the same degree 13, and the normalized fibres have the
same genus. The projective
[simultaneous normalization criterion of Chiang-Hsieh and Lipman](https://www.math.purdue.edu/~jlipman/papers/Normal.pdf)
over the local DVR then gives good reduction with exactly these
smooth special fibres.

## First derivative on the two-cusp disc

On the affine normalized reduction use differentials
\(a(H,V)\,dH/F_V\), with \(\deg_V a<11\).
At an ordinary node the regularity condition is that \(a\) vanish
there: \(dH/F_V\) has a simple pole on each branch, whereas at a
smooth finite point a different plane coordinate gives a regular
local generator. At infinity \(dH\) has pole order 12 and
\(F_V\) pole order 130. The 60 monomials \(H^iV^j\) of weight at
most 118 in the specified range have distinct weights. The 58
nodal equations cut out a two-dimensional space, which therefore
gives a basis of regular differentials. In particular the replay
does not evaluate a plane differential at an unresolved node.

Let \(v=V-V_0\), where \(V_0\) is the nodal coordinate at \(H=1\),
and \(u=H-1\). Write the tangent cone as \(Au^2+Buv+Cv^2\), with
slopes \(\beta_1,\beta_2\). The two normalized branch values of
the differential divided by \(du\) are
\[
\frac{a_H+\beta_i a_V}{B+2C\beta_i}\qquad(i=1,2).
\]
Their sum is \(a_V/C\). Since \(s=1/t=(H-1)/H\) has derivative 1
in \(u\) at the node, this is also the tangent in the common
rational parameter \(s\). Across the four places, the gradients
of the two differential numerators have nonzero determinants
\(23,119,115,11\) in the replay bases. Thus the two canonical
images at each cusp pair are distinct and the derivative of the
whole degree-two Abel map is nonsingular there. In particular
the common-parameter vector does not vanish.

## Jacobian orders and torsion

With the basis \(a\,dH/F_V,b\,dH/F_V\), the ratio \(x=b/a\)
is the canonical degree-two coordinate. The function
\(y=dx/(a\,dH/F_V)\) is anti-invariant, and \(y^2\) is a polynomial
of degree at most six in \(x\): the only possible poles are over
\(x=\infty\), where the zero divisor of \(a\,dH/F_V\) is the
canonical fibre. The replay recovers it uniquely by linear
algebra and counts its points over \(\mathbf F_{181}\) and
\(\mathbf F_{181^2}\), including the points at infinity.

| \(r\bmod181\) | Frobenius trace | Second Weil coefficient | Jacobian order |
|---:|---:|---:|---:|
| 25 | 24 | 351 | 28745 |
| 79 | 12 | 30 | 30608 |
| 102 | 24 | 351 | 28745 |
| 156 | 12 | 30 | 30608 |

The orders are coprime, so prime-to-181 torsion over \(k\) is
trivial. Each local field is \(\mathbf Q_{181}\), where the kernel
of good reduction is torsion-free (the formal-group logarithm is
injective on parameters in \(181\mathbf Z_{181}\)); the orders
are prime to 181 as well. Therefore the full torsion is trivial.
The rational simple cusp over \(H=0\) and unique cusp over
\(H=\infty\) give distinct degree-one points, so their difference is
nonzero and has infinite order. The remaining global question is
whether the completed Mordell–Weil span contains the common-parameter
line across the four places.

Replay with Python and python-flint:

```sh
python scripts/signature_3511_a5_at_181.py
```
