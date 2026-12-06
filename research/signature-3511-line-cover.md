# An all-size reduction of the reducible sector of (3,5,11)

This note gives the initial geometric reduction. The later
[paired 19-adic argument](signature-3511-reducible-exclusion.md)
excludes the reducible sector at every size; the odd-output
irreducible sector of the full signature remains open.

Let \(K=\mathbf Q(\sqrt5)\), \(\phi=(1+\sqrt5)/2\),
and take the Frey family in
[Jaswal §2.2](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf).
On \(U=\mathbf P^1_K\setminus\{0,1,\infty\}\) it is given by
\(v^2=5u^6-12u^5+10tu^3+t^2\). Its Jacobian has the
named real multiplication over \(K\). Since 11 splits in \(K\),
projectivizing the rank-two torsion for either prime above 11
defines a degree-12 finite étale cover of \(U\). A reducible
specialization over \(K\) supplies a \(K\)-point of this cover
over \(t=-X^5/Y^3\). The two components of the real multiplication
give conjugate covers. In the source reducibility criterion,
geometric reducibility implies an actual line over the residue
field by oddness at a real place.

## Genus and branch data

The following trace calculation uses the geometric (constant-free)
monodromy. The explicit coordinate changes are from Lemma 2.1.

- At \(t=0\), write \(Y=1\), \(X^5=-t\) in the integral family
  \(V^2=U^6+10XU^3+12YU+5X^2\). The smooth limiting fibre is
  \(C_{0,1}\). A fifth-root rotation on \(X\) acts on it by
  \((U,V)\mapsto(\zeta_5^2U,\zeta_5V)\) or its inverse.
  On the two holomorphic differentials the eigenvalues are
  \(\zeta_5\) and \(\zeta_5^3\); combining with inverse eigenvalues
  gives the two rank-two traces \(\phi-1\) and \(-\phi\).
- At \(t=\infty\), take \(X=1\), \(Y^3=-1/t\). The special
  fibre is \(C_{1,0}\); rotation of \(Y\) acts by a cube-root
  rotation on \(U\), giving trace \(-1\) in both rank-two
  factors.
- At \(t=1\), the special fibre has two nodes and rational
  normalization (Proposition 2.5(c)). At a node \(u=r\),
  \(r^2-r-1=0\), the derivative in \(t\) of the sextic is
  \(20r+12\ne0\). Thus both nodes smooth to order one.
  The two independent primitive vanishing cycles give a
  monodromy operator with primitive rank-two image; the
  split real multiplication at 11 decomposes it into one
  nonzero unipotent transvection on each summand. This is
  the Picard–Lefschetz input to the branch-cycle computation.

The selected traces modulo 11 are therefore \(3\) or \(7\)
at 0, \(-1\) at infinity and 2 at 1. The accompanying
[exact matrix replay](../scripts/signature_3511_monodromy.py)
normalizes the cusp transvection by a change of basis, enumerates
all possibilities for the other two matrices, and verifies one
orbit for each of the two zero-fibre traces. Both generate
\(\mathrm{SL}_2(\mathbf F_{11})\), so the projective line cover
is geometrically connected. In the order \((0,\infty,1)\) the
cycle lengths are
\[
(5,5,1,1),\qquad(3,3,3,3),\qquad(11,1).
\]
Riemann–Hurwitz gives \(2g-2=-24+8+8+10=2\), hence genus 2
for each of the two covers. Both points over \(t=1\) are
individually \(K\)-rational because their ramification indices
are distinct. The script checks the finite group calculation;
it does not compute a curve equation or a rational-point list.

## Why the nodal fibre survives ordinary trace tests

The common reducible semisimplification allowed by Jaswal’s
Proposition 6.4 has trace \(\theta_{15}(\mathfrak q)
(1+N\mathfrak q)\) at auxiliary primes. At the nodal fibre
\(t=1\) the branches are defined over
\(K(\sqrt{3(\phi+2)})=\mathbf Q(\zeta_{15})^+\)
(Proposition 2.5(c)). The sign of multiplicative Frobenius
at a good auxiliary prime is exactly the character of that
quadratic extension, \(\theta_{15}\). Thus sample after sample
of ordinary Frobenius traces that allows \(t\equiv1\) cannot
exclude this profile. The next useful step is to obtain an
explicit model of the connected genus-two line cover and
determine the pertinent \(K\)-points. The four-level Hecke
analysis of the irreducible sector is a separate task.

The [exact reduction fingerprints](signature-3511-cover-fingerprint.md)
distinguish the two conjugate covers at split good primes and rule out
replacing either Jacobian by a base change from \(\mathbf Q\), even up to
\(K\)-isogeny. They can test proposed models but do not settle rational
points.

The [coefficient-prime audit](signature-3511-reducible-at-eleven.md)
forces \(330\mid Z\) and restricts the projective splitting extensions
in the reducible sector to a fixed Kummer space.

The [exact equations and monodromy replay](signature-3511-line-model.md)
now identify both genus-two models over \(K\). The rational-point calculation
on these models remains open.
