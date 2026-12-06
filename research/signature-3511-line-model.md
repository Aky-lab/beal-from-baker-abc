# Exact equations for the two (3,5,11) line covers

We give equations over \(K=\mathbf Q(\sqrt5)\) for the two genus-two
covers that parametrize a rational mod-11 RM torsion line in the
[(3,5,11) Frey family](signature-3511-line-cover.md). The moduli
interpretation, not just the ramification partitions, is checked.
Determining the pertinent \(K\)-points remains open; this is
**not a global exclusion**.

## Model and Belyi map

Write \(\phi=(1+\sqrt5)/2\). The model for \(D_4\), as labelled by
the [oriented reduction fingerprints](signature-3511-cover-fingerprint.md), is
\[
\begin{split}
 W^2={}&16u^6-(1416+216\phi)u^4-(6736+3160\phi)u^3\\
 &-(2286+17901\phi)u^2+(26016-38154\phi)u-56143+25623\phi .
\end{split}
\]
Replace \(\sqrt5\) by its conjugate to get \(D_7\).

The full map is specified exactly by
[39 coefficient triples](data/signature-3511-line-model.txt).
Each triple \([a,b,c]\) represents \((a+b\sqrt5)/c\).
Read the rows as follows:
- First 5: coefficients of \(f(x)\) in degrees 0 through 4.
  The degree-5 coefficient is 0 and the degree-6 coefficient is 1.
- Next 13 and 10: coefficients of \(A(x)\) and \(B(x)\) in
  ascending order, respectively.
- Next 3: \(c,k_0,k_1\), in that order.
- Last 8: nonleading coefficients of monic polynomials \(S,T,R\)
  of degrees \(2,2,4\) in that order, ascending within each block.

On \(y^2=f(x)\) the map is
\[
 d=x-c,\qquad H=\frac{A(x)+B(x)y}{d},\qquad t=\frac{H}{H-1}.
\]
Here \(x=\gamma u,\ y=\gamma^3 W/4\), with
\(\gamma=(208284-47181\phi)/885529\).
The polynomial identities verified exactly over \(K\) are
\[
 A^2-fB^2=d k_0 S^5T,\qquad (A-d)^2-fB^2=d k_1 R^3.
\]
Together with the nonvanishing and squarefreeness checks in the
replay, they prove the branch partitions. In detail, \(H\) has a
pole of order 11 at the infinity with \(y/x^3=+1\) and a simple
pole at the point over \(x=c\) with \(y=A(c)/B(c)\). The other
infinity and the other point above \(x=c\) are regular. At either
finite value \(H=0,1\), the respective identity gives the indicated
zero multiplicities by taking the norm down to the \(x\)-line.
The branch polynomials are disjoint from \(fB\), so away from
the pole of \(H\) above \(c\) each relevant \(x\)-coordinate supports
just one zero; at \(c\) the factor \(d\) removes precisely the
simple pole contribution in the norm. Thus \(H=0\) has orders
\(5,5,1,1\), \(H=1\) has orders \(3,3,3,3\), and \(H=\infty\)
has orders \(11,1\). These exhaust the total ramification by
Riemann–Hurwitz.

## Certified identification

The three partitions alone do not identify the cover. Eliminate
\(y\) to get the degree-12 polynomial in \(x\) over the \(H\)-line:
\[
 P_H=(1-H)k_0S^5T+Hk_1R^3+H(H-1)d.
\]
Using the real embedding \(\sqrt5<0\), the
[complex-ball replay](../scripts/signature_3511_model_monodromy.py)
isolates its twelve roots at the endpoints of dyadic subsegments
of two polygonal loops enclosing 0 and 1 individually. For each
subsegment, it checks disjoint root disks and applies Rouché's
theorem uniformly: the linear term at the initial center
dominates the constant and higher terms plus the parameter
variation. Enclosed roots at the two ends are thereby paired
without an unverified nearest-root choice. This gives two exact
permutations; the replay finds their common conjugator to the
natural \(\mathrm{PSL}_2(\mathbf F_{11})\) line action, with the
required branch-cycle triple. The conjugacy class of the ordered
triple is one of the two in the
[mod-11 branch enumeration](../scripts/signature_3511_monodromy.py).

The same replay checks that the geometric automorphism group
over the marked line is trivial. The isomorphism to the matching
Frey cover over \(\overline K\) is therefore unique and descends
to \(K\). To orient the two covers without needing a choice of
complex branch labels tied to real multiplication, reduce
at \(\sqrt5\equiv9\pmod {19}\). Counting every fibre over
\(\mathbf F_{19}\), including the three branch fibres, gives
the exact oriented counts of \(D_4\), not \(D_7\).

The equations were found by using the two rational order-5
points in characteristic 19 to impose linear vanishing jets on
\(L(11P+Q)\), where \(P,Q\) are the cusps of pole orders 11 and 1.
The norm identities were then lifted 19-adically and recognized
over \(K\). The verification above is independent of the search
and recognition.

## First Jacobian information

The Jacobian over \(K\) has torsion exactly \(\mathbf Z/2\).
The two prime ideals over 19 give Jacobian orders 406 and 480,
whose gcd is 2. At the place over 29 with \(\phi\equiv6\), the
order is 974, ruling out 19-primary torsion as well. The
rational Weierstrass points \(u=\phi-5,\,7-5\phi\) give the
nonzero 2-torsion class. All these reductions are good, and
the [exact point-count replay](../scripts/signature_3511_model_torsion.py)
counts the curve over residue fields and their quadratic extensions.

The difference of the two \(K\)-rational cusps over \(t=1\) has
infinite order: if its order were 2, twice the order-11 cusp
would support a degree-two function by itself. That cusp is the
non-Weierstrass infinity \(y/x^3=+1\) on the even sextic.
Consequently the Jacobian has positive rank. The separate [rank certificate](signature-3511-line-rank.md) proves
rank exactly two. The rational-point calculation is still needed.

## Replay

With PARI/GP, Python, SymPy and python-flint, from the repo root:

```sh
work=$(mktemp -d)
gp -fq scripts/signature_3511_oriented_trace.gp > "$work/oriented"
python scripts/signature_3511_line_model.py "$work/oriented"
python scripts/signature_3511_model_monodromy.py
python scripts/signature_3511_model_torsion.py
```
