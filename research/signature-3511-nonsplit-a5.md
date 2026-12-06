# Nonsplit CM: a degree-two divisor on an index-11 quotient

The subsequent [rank proof and three-place test](signature-3511-nonsplit-exclusion.md) exclude the nonsplit-CM branch at every size.

The [nonsplit-CM branch](signature-3511-nonsplit-frontier.md) of the
signature \((3,5,11)\) gives a rational degree-two divisor on a second
genus-two curve. The divisor specializes to a **single specified
reference divisor** at all four places over 181; there is no
matching ambiguity among the places, as there was in the
three-line construction. The [normalized reduction at 181](signature-3511-a5-at-181.md)
proves the Abel tangent is nonzero and the Jacobian torsion is trivial.
The [exact hyperelliptic model](signature-3511-a5-hyperell.md) is available for descent.
The global logarithm comparison remains open, so this is not an exclusion.

Let \(K=\mathbf Q(\sqrt5)\) and \(k=K(\sqrt{-11})\).
The geometric splitting group of the [line cover](signature-3511-line-cover.md)
is \(\mathrm{PSL}_2(11)\). The arithmetic group over \(K\) has quotient
by the geometric group given by the cyclotomic determinant squareclass.
Indeed the RM plane has cyclotomic determinant; the quadratic
character of \(\mathbf F_{11}^\times\) cuts out the quadratic
subfield of \(\mathbf Q(\zeta_{11})\), namely \(\mathbf Q(\sqrt{-11})\).
Over \(k\) take the quotient by either class of \(A_5\) subgroups.
On eleven cosets the branch cycles at \(t=0,\infty,1\) have partitions
\((5,5,1),(3,3,3,1,1),(11)\). The Riemann–Hurwitz deficits are
\(8+6+10=24\), so the smooth quotient has genus two. The unique simple
point over 0 and the unique point over 1 are both individually
\(k\)-rational. The two quotients are conjugate over \(K\).
The partitions hold for both RM orientations.

## A separating resolvent

Label the twelve generic roots \(x_i\) in the [explicit line model](signature-3511-line-model.md)
using its certified complex rooted monodromy. Write 11 for infinity
in the projective line over \(\mathbf F_{11}\). The subgroup generated
by \(\left(\begin{smallmatrix}0&1\\2&0\end{smallmatrix}\right)\)
and \(\left(\begin{smallmatrix}0&1\\6&4\end{smallmatrix}\right)\)
has order 60 (the generators have orders 2 and 3, and the product
order 5), and is the full stabilizer in \(\mathrm{PGL}_2(11)\) of
\[
m_0=\{(0,5),(1,3),(2,6),(4,7),(8,9),(10,11)\}.
\]
The second matching orbit is obtained by applying
\(\operatorname{diag}(2,1)\) to \(m_0\) before taking its
\(\mathrm{PSL}_2(11)\)-orbit. For either orbit \(\mathcal M\),
an equation for the quotient function field is
\[
\prod_{m\in\mathcal M}\left(W-\sum_{(i,j)\in m} x_i x_j\right)=0.
\]
The replay **certifies** separation by computing disjoint complex ball
enclosures for all 22 values at \(H=(1+i)/2\) from the root
continuation. The stabilizer is thus exactly the stated subgroup,
not a larger stabilizer of the chosen value. Normalization is
understood; a special parameter where this resolvent is singular
does not invalidate the quotient of the covers.

### Exact polynomial equation

An explicit equation of degree 11 in \(V\) is stored in
[eleven coefficient rows](data/signature-3511-a5-equation.txt).
Put \(r=\sqrt5+\sqrt{-11}\), so \(r^4+12r^2+256=0\).
Row \(j\), starting at \(j=1\), gives the coefficient of
\(V^{11-j}\) in increasing powers of \(H\). A quadruple
\([a,b,c,d]\) is \(a+br+cr^2+dr^3\). The leading coefficient in
\(V\) is 1; replacing \(\sqrt{-11}\) by its negative gives the other
matching orbit. As before \(t=H/(H-1)\).

Here is the exact reconstruction certificate. Set
\(q_i=2x_i/\gamma\), let \(M=1311272374102\) and put
\(L=M(1-H+H k_1/k_0)\). The replay checks that the line polynomial
for \(q_i\), scaled to have leading coefficient \(L\), belongs to
\(\mathcal O_K[H,q]\). Thus \(z_i=Lq_i\) are integral over
\(\mathcal O_K[H]\), as are the coefficients of the orbit
polynomial in the matching values \(\sum z_i z_j\).
At \(H=\infty\) only the elevenfold cusp has an \(x\)-pole and it
is simple there; hence \(x_i=O(H^{1/11})\). The coefficient of
degree \(j\) in matching values has \(H\)-degree at most
\(\lfloor24j/11\rfloor\). The replay encloses all coefficients
by interpolation at 25 dyadic parameters, with certified
continuation from the monodromy basepoint for both embeddings
of \(K\). It verifies the complex-conjugation swap of the two
orbits and uniquely recovers each coefficient by its four
integer traces against \(1,\sqrt5,\sqrt{-11},\sqrt{-55}\).

At the finite zero of \(L\), the line polynomial loses exactly
one degree in \(x\), checked by its \(x^{11}\) coefficient. Only
one root has a pole there and it is simple, since the parameter
is not a branch value. Every matching term uses two different
roots. Consequently a single factor \(L\), rather than \(L^2\),
suffices to clear all its finite poles. The replay divides
coefficient \(j\) exactly by \(L^j\) and scales it by
\((16/3)^j\), giving the integral equation stored above for
\(V=(16/3)L\sum q_iq_j\). Its coefficient of \(V^{11-j}\) has
\(H\)-degree at most \(\lfloor13j/11\rfloor\). This is a plane
equation for the quotient function field, not yet a reduced
hyperelliptic model.

## The divisor at 181

In the matrix model take the nonsplit Cartan projective classes
of \(\left(\begin{smallmatrix}a&2b\\ b&a\end{smallmatrix}\right)\);
the normalizer adds \(\operatorname{diag}(1,-1)\). The intersection
of the normalizer with \(\mathrm{PSL}_2(11)\) has orbit sizes
\(2,3,6\) in each quotient action. Its two-element orbit is
exactly the fixed set of the Cartan's order-three subgroup. A
candidate nonsplit-CM congruence therefore gives a degree-two
effective divisor \(D\) over \(k\) with both points over the
same rational \(t\).

Use the published local comparison at 181:
\(181\mid Y\), \(X\) is a local cube unit, and the cube-root
chart realizes the cusp inertia as the order-three Cartan
subgroup. The irreducible trace-zero linear Frobenius has
projective representative
\(\left(\begin{smallmatrix}0&2\\1&0\end{smallmatrix}\right)\).
The difference between local and global linear identifications
centralizes that Frobenius in the linear group, hence belongs
projectively to the Cartan and preserves the order-three group.
The RM-exchanged case uses the same local comparison as on the line
cover. Consequently, at every one of the four places, the two
points specialize to the two **simple** cusps above \(t=\infty\),
and Frobenius interchanges them. Their sum \(D_0\) is rational over
\(k\); it is defined as the simple part of the fibre. This gives
a single Abel–Jacobi class \([D-D_0]\) in the kernel of reduction
at all four places, when working in the tame local cusp charts.
The next step is a rank bound and comparison with the
[checked Abel derivative](signature-3511-a5-at-181.md)
in the common rational parameter \(s=1/t\).

Run the exact finite-group and complex-ball replay (python-flint
and SymPy required):
```sh
python scripts/signature_3511_a5_matching.py
python scripts/signature_3511_a5_equation.py
```
