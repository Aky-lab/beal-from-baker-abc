# The A5 Jacobian has rank at least four; rank four would exclude nonsplit CM

The needed rank-four hypothesis is now [proved without GRH](signature-3511-nonsplit-exclusion.md).

For signature \( (3,5,11) \), the Jacobian of the
[A5 matching quotient](signature-3511-nonsplit-a5.md) has rank at least
four over \(k=\mathbf Q(\sqrt5,\sqrt{-11})\).
If its rank is exactly four, the nonsplit-CM branch is impossible
at **every size**, using any three of the four places over 181.
No rank upper bound is obtained here.

Let \(P\) be the unique cusp over \(H=\infty\), and \(C,A,B\) the
simple and two fivefold cusps over \(H=0\). The incidence row
of size five from the other quotient's unique simple cusp at
zero must select a whole five-orbit of inertia. Thus one of
\(5A,5B\) is rational, and both cusps are individually
defined over \(k\). The [incidence action](signature-3511-a5-incidence.md)
on the Jacobian sends \(E=[C-P]\) to five times one of
\([A-P],[B-P]\). We test both possibilities locally.

At \(H=1\), write \(D_0\) for the two simple cusps and \(Q\) for
the **omitted** triple cusp from the incidence image of that
pair. Indeed the two fixed cosets of the order-three subgroup
have incidence weights 2 on the other fixed cosets, 1 on two
three-orbits, and 0 on the third three-orbit. Thus the omitted
cusp is rational; locally it must be the unique rational triple
cusp. The incidence sends \([D_0-2P]\) to
\([D'_0-2P']-3[Q'-P']\), using the full-fibre relation.
The four classes tested are \(E\), the fivefold cusp difference
selected by incidence, \([D_0-2P]\), and \([Q-P]\).

Use the differential basis of the
[normalized reduction](signature-3511-a5-at-181.md), with its
two pivots fixed at 1 over each \(\mathbf Z_{181}\).
Here are the reductions of \(\log/181\) of the cusp differences,
and the derivative \(\tau\) of the common-parameter log of
\([D-D_0]\). The two fivefold columns are in local replay order,
not an assumed global alignment.

| \(r\bmod181\) | Fivefold difference | Other fivefold difference | \(E\) | \(D_0-2P\) | \(Q-P\) | \(\tau\) |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | (52,27) | (102,165) | (135,126) | (44,156) | (83,56) | (109,71) |
| 79 | (26,129) | (0,3) | (51,64) | (48,117) | (146,156) | (93,27) |
| 102 | (60,80) | (56,6) | (144,113) | (151,155) | (116,132) | (153,121) |
| 156 | (32,86) | (133,45) | (80,69) | (122,44) | (155,17) | (90,2) |

For each triple of places and either fivefold column choice
independently at each place, the five columns, including the
tangent, have rank five over \(\mathbf F_{181}\). This proves
the rank lower bound and gives a saturated lattice from the
four cusp columns. If the rank is four, every global log
lies in their span. A genuine nonsplit-CM candidate lies on
the two-cusp disc with common rational parameter \(s=1/t\) in
\(181\mathbf Z_{181}\setminus\{0\}\). The sum of the two integral
divided differentials gives
\(\log([D-D_0])/s\equiv\tau\pmod{181}\):
terms of order \(n\ge2\) after division are divisible by 181 since
\(n-1-v_{181}(n)\ge1\). This is the same division at all places,
and saturation would put its reduction in the four cusp columns'
span, contrary to the calculation.

## Replay of the logarithms

The [PARI/GP replay](../scripts/signature_3511_a5_log.gp) computes the
degree-130 discriminant directly from the monic plane equation in
characteristic zero and checks it is a constant times
\(H^8(H-1)^8 R(H)^2\) with \(R\) monic of degree 57.
A fraction-free linear subresultant gives the nodal coordinate
modulo \(R\), and its leading coefficient is a unit in all four
local residue algebras. With the additional node at \(H=1\),
the same 58 nodal equations lift the two adjoints over
\(\mathbf Z_{181}\). The replay uses precision \(181^{100}\),
checks the nodal equations and the canonical sextic fit,
and evaluates the cusp images. At the ordinary node, the two
branch images require the slope and the next Taylor coefficient. At \(H=\infty\) it uses
\(z=H^7/V^6\) and the two highest weights of the adjoints
to recover the canonical coordinates.

For the logarithm in each local sextic, the script lifts a
Weierstrass point over an unramified extension and moves it to
infinity to use an odd-degree model. It multiplies each
difference by the exact order of the reduced Jacobian (over the quadratic residue field for the
two separate simple cusps at the node), translates
to a pair of distinct smooth points, and sums their first-order
Abel integrals. Division by the same order (a 181-adic unit)
and by 181 gives the table. All entries land in the ground
residue field. The script checks the resulting matrices for all
four triples of places and all eight alignments per triple.

```sh
python scripts/signature_3511_a5_at_181.py
gp -fq scripts/signature_3511_a5_log.gp
```
