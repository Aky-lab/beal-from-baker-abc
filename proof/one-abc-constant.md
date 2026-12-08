# Beal under one numerical abc inequality

**Conditional theorem.** Suppose every positive pairwise coprime triple \(U+V=X\) of cubefull integers satisfies \(X\le 1024\,\operatorname{rad}(UVX)^{5/4}\). An integer is cubefull if every prime dividing it has valuation at least three. Every primitive Beal counterexample lies in this locus. Then Beal's conjecture holds. The proof uses the classical results named below and a finite exact computation. No recent classification, Baker factorial bound, or GRH is used. The unrestricted numerical hypothesis is false; see the [correction](../ERRATUM.md) for a published counterexample. No logical comparison between the restricted hypothesis and Baker's hypothesis is asserted.

Reduce each exponent \(>2\) to \(4\) or an odd prime dividing it. All bases exceed one by Mihăilescu's theorem: the unique pair of consecutive nontrivial powers has exponents \(2,3\) and does not have an expression with both exponents \(>2\); the case \(1+1=2\) cannot be a third power or higher. In any primitive solution all three bases are pairwise coprime, since a prime dividing two of the three terms divides the third. Let the sorted normalized exponents be \(a\le b\le c\), and set \(R=\operatorname{rad}(UVX)\). Then
\[
  2^c\le X,\qquad
  R\le X^{\sigma},\qquad \sigma=1/a+1/b+1/c.
\]
If \(a=b=3\) and \(c\ge11\), the assumed inequality gives \(c/6-5/4\le 10\), so \(c\le67\). All smaller \(c\), and those through 67, are covered by the signed classification summarized in [Bennett–Bruni–Freitas, Theorem 1.1](https://personal.math.ubc.ca/~bennett/BeBrFr-final.pdf#page=1). Signs can be moved across the equality into odd-powered bases, allowing the two cube terms to be written on the same side.

Otherwise \(1/a+1/b\le7/12\). If \(c\ge43\), \(1-(5/4)(7/12+1/c)>0\), so \(13c/48-5/4\le10\), a contradiction. Thus \(c\le41\). The signed fourth-power difference at odd prime exponent is [Cao, as invoked in Kihel–Levesque, Theorem 2.1(i), \(m=0\)](https://doi.org/10.4153/CMB-2002-028-1). Fourth-power sums with \(c\ge4\) use [Bennett–Ellenberg–Ng, Theorem 1](https://www.cs.uleth.ca/~nathanng/RESEARCH/BeElNgdraftFINAL.pdf) (the second fourth power is a square); fourth-power sums equal to cubes and signed fifth-power sums equal to cubes use the [Darmon–Merel–Poonen results stated in Theorem 1.6](https://doi.org/10.4153/CMB-2002-028-1). This removes the sorted \((3,4,4)\), \((4,4,c)\), and \((3,5,5)\) rows. The remaining exclusions before enumeration are \((3,4,5)\) by [Siksek–Stoll](https://arxiv.org/abs/1103.1979) and \((3,4,7)\) by [Poonen–Schaefer–Stoll, Theorem 1.1](https://arxiv.org/abs/math/0508174), whose signed primitive solutions with all terms nonzero have no square first base in \(u^2+v^3=w^7\). The cube and seventh power allow either sign, so this covers every orientation.

For every other sorted row, check the exact integer \(d=4abc-5(ab+ac+bc)>0\). Then \(X\le 2^{40abc/d}\le 2^{\lceil40abc/d\rceil}\). Enumerate the bases \(y,z\ge2\) of the \(b,c\) terms up to this common bound. Both possible positive values of the \(a\)-power are \(y^b+z^c\) and \(|y^b-z^c|\); there is no orientation left out. A residue screen only eliminates numbers that are not \(a\)-th powers modulo an explicitly generated modulus. Each surviving value is tested by an integer binary search, with \(\gcd(y,z)=1\) required. For each tested row the certificate records its inclusive dyadic bound, base limits, pair count, exact root checks, and rejected nonprimitive hits.

Run the dependency-free [BigInt replay](../research/check-beal-one-abc-constant.mjs). Result: **85 nonempty exponent rows, 12,552,511 base pairs, 58,222 exact root checks, 30 nonprimitive power hits, and zero primitive hits**. The prefilters can be removed without changing the coverage; using only exact power residues is what makes this audit short. This certificate proves no higher value of the abc constant and does not purport to prove the numerical abc inequality itself.

Independent check: [direct C++17 replay](../research/check-beal-one-abc-constant-direct.cpp), built with `c++ -O3 -std=c++17` (128-bit integer support required), enumerates every pair and tests membership in a sorted exact power list, without any modular filters. It independently returns `85 12552511 30 0` (rows, pairs, imprimitive hits, primitive hits).

## A computation-free quality threshold on the perfect-power locus

The same classical inputs give a second sufficient hypothesis:
\[
 X\le R^{105/71}
\]
on primitive triples of nontrivial perfect powers with exponents \(>2\).
In fact **any Beal counterexample satisfies \(X>R^{105/71}\)**.
Write its sorted normalized exponents as \(a\le b\le c\). If two
exponents are \(3\) and \(c<105\), use the stated classical sum-of-two-cubes
classification (which covers all these exponents, including 4).
If two exponents are \(3\) and \(c\ge105\),
\(\sigma\le 2/3+1/105=71/105\).
For every other case, remove the fourth-power and low signatures listed
above. If \(a\ge5\), then \(\sigma\le3/5\). If \(a=4\), the next
exponent is at least \(5\), so \(\sigma\le1/4+2/5=13/20\).
If \(a=3,b=4\), then \(c\ge11\) and \(\sigma\le89/132<71/105\).
If \(a=3,b=5\), then \(c\ge7\), giving \(\sigma\le71/105\);
if \(a=3,b\ge7\), then \(\sigma\le13/21<71/105\).
Finally, \(R<X^\sigma\), strictly, because both positive summands
are strictly smaller than \(X\). This proves the claimed threshold
without a numerical height search, a GRH input, or a new preprint.
The normalized pair \((3,5,7)\) is where this reciprocal argument
reaches equality; the argument does not assert that a primitive solution
exists there.

Combining with the finite theorem above, any counterexample in fact has
\[
 X>\max\{1024R^{5/4},\,R^{105/71}\}.
\]
Thus it is enough to prove the pointwise upper bound by this maximum
only on the perfect-power locus, where a different branch is allowed
for different \(R\). The power branch is the larger one once
\(R\ge2^{568/13}\). This is not a proposed bound on *all* coprime
\(abc\) triples: already \(2+3^{10}\cdot109=23^5\) has
\(R=15042\) and \((23^5)^{71}>15042^{105}\).
