# Detailed Baker proof and earlier reductions

The numbering below is retained for cross-references. The conclusion is in [§6.230](#6230-the-terminal-signature-and-beal-under-bakers-explicit-abc-conjecture). This snapshot is the Baker-specific extract, not the broader research notebook.

### 6.206. An exact Baker cutoff for the whole two-cube family

The conditional program here assumes **Baker's explicit abc inequality for \(X>2\)**, not ordinary abc. In the notation \(A+B=X\), \(R=\operatorname{rad}(ABX)\), \(k=\omega(R)\), it is \(X<(6/5)R(\log R)^k/k!\). Ordinary abc gives finiteness simultaneously for all Beal signatures: after the Fermat case \((3,3,3)\), the reciprocal sum is at most \(11/12\), so using \(\varepsilon=1/22\) gives \(X\le K_\varepsilon^{24}\), without furnishing a numeric \(K_\varepsilon\).

For the explicit hypothesis, the exponential series at \((\log R)/5\) gives
\[
       \frac{(\log R)^k}{k!}\le 5^k R^{1/5}.
\]
Moreover \(5^k\le R^{1/4}\prod_{q<625,\ q\ {\rm prime}}(5/q^{1/4})\): each prime \(q\ge625\) makes a contribution at most one, and inserting missing factors for \(q<625\) only increases the product. If \(P\) is the product of those 114 primes, the fourth power of the resulting constant is \(6^4 625^{114}/(5^4P)<2^{202}\) by [an integer comparison](../research/check-beal-baker-two-cubes.mjs). Thus
\[
                    X<2^{101/2}R^{29/20}.
\]
In each orientation of \(\{3,3,p\}\), \(R\le X^{2/3+1/p}\); all bases are at least two by Mihăilescu's theorem and the impossibility of \(1+1\) being a nontrivial perfect power. For \(p\ge1559\), combining with \(X\ge2^p\) now gives \(p/30-29/20<101/2\), which is false. Every smaller prime exponent is covered by [Chen–Siksek, Theorem 2](https://wrap.warwick.ac.uk/id/eprint/27755/), and exponent four is the two-cube case of Bruin’s *On powers as sums of two cubes*, also stated in [Bennett–Bruin–Freitas, Theorem 1.1](https://personal.math.ubc.ca/~bennett/BeBrFr-final.pdf#page=1). In the other two orientations, moving the cube across the equality leaves the same signed equation \(x^3+y^3=z^p\). This removes the **entire** two-cube family under Baker without invoking the recent Jaswal preprint or GRH. The family was already disposed of in [Laishram–Shorey, Theorem 3 and §5](https://www.isid.ac.in/~shanta/PAPERS/ABCExplicitI.pdf); the short integer certificate makes this step independently reproducible.

The useful next task for a conditional proof is the audited intersection of the remaining signatures. The [later fixed-base preprint](https://isitsolved.com/journal/2611.00461/the-modular-method-for-beals-3-4-p-with-the-base-fixed) claims a closure for \(\{3,4,23\}\) under the same Baker input. Its local level, newform comparisons and final exceptional powers are separate audit gates; its Lean receipt alone does not establish that closure.


### 6.207. Certified orientation-sensitive Baker cutoffs for the 23rd-power base

Let \(C\) be the base of the 23rd power in a primitive \(\{3,4,23\}\) equation, and put \(X=A+B\), \(z=\log X\), \(R=\operatorname{rad}(ABX)\) as above. Write \(u,v\) for the two input exponents, so \(\sigma=173/276\) is the sum of all three reciprocals. Maximizing \(t^{1/u}(1-t)^{1/v}\) on \(0<t<1\), where \(t=A/X\), gives the sharp elementary loss
\[
  \log R\le\sigma z-d_{u,v},
  \qquad d_{u,v}=\frac1u\log\frac{u+v}{v}+\frac1v\log\frac{u+v}{u}.
\]
It is important here to use \(A+B=X\), rather than separately bounding both inputs by \(X\).

Under Baker's hypothesis, the universal bound in §6.206 gives \(z<(101/2)\log(2)/(1-(29/20)\sigma)<385\), hence \(\log R<242\). The first 60 primes already have log-product greater than 242, so \(1\le k=\omega(R)\le59\). Let \(P_k\) be the product of the first \(k\) primes. To disprove \(C\ge C_0\) it suffices to show
\[
  F_k(z)=(1-\sigma)z+d_{u,v}
     -\log(6/5)-k\log(\sigma z-d_{u,v})+\log(k!)>0
\]
for all \(z\ge\max(23\log C_0,(\log P_k+d_{u,v})/\sigma)\).
Baker would require \(F_k(z)<0\). For the three cutoffs below, \(F_k\) is increasing from \(23\log C_0\) onward for every \(k\le59\), since \(F'_k=1-\sigma-k\sigma/(\sigma z-d_{u,v})\). Thus only the left endpoint needs checking.

The [integer interval replay](../research/check-beal-baker-3423-cutoff.mjs) verifies all 177 endpoint inequalities. It uses a lower bound for \(d_{u,v}\) (which only weakens the test), directed rational logarithm bounds from the series for \(2\operatorname{arctanh}((x-1)/(x+1))\) after powers-of-two range reduction, and no floating-point comparison. The resulting bounds on \(C\), in the three orientations, are
\[
\begin{array}{c|c|c}
(u,v)&\text{exponent of }X&C\text{ at most}\\ \hline
(4,23)&3&9875\\
(3,23)&4&9844\\
(3,4)&23&6964 .
\end{array}
\]
This independently certifies and improves the height gate of the [fixed-base preprint](https://isitsolved.com/journal/2611.00461/the-modular-method-for-beals-3-4-p-with-the-base-fixed), whose quoted common cutoff is 13,441. It does not audit the preprint's newform sieve or prove the signature away from that sieve.


### 6.208. An independent Baker-only closure of the signature \(\{3,4,23\}\)

**Theorem.** Under Baker's explicit abc inequality for \(X>2\), no primitive positive solution has exponent multiset \(\{3,4,23\}\).

Write the signed equation as \(a^2+b^3=s C^{23}\), where \(a\) is the square of the fourth-power base, \(b\) is the signed cubic base, and \(s\in\{1,-1\}\). The bound of §6.207 gives \(2\le C\le9875\) in all orientations. We give an independent exclusion using the seven rational comparators of [Freitas–Naskręcki–Stoll, Lemma 2.3 and Proposition 2.4](https://www.mathe2.uni-bayreuth.de/stoll/papers/genfermat-final.pdf#page=6), instead of the larger untwisted newform comparison of the fixed-base preprint. The two cited results do not use GRH. They supply one comparator \(E_0\) and one \(d\in\{\pm1,\pm2,\pm3,\pm6\}\) such that the 23-torsion of the \(d\)-twist of the Frey curve \(E:y^2=x^3+3bx-2a\) agrees with \(E_0[23]\).

For each prime \(5\le q\le97,\ q\ne23\), make the following two tests, keeping the **same** pair \((E_0,d)\) at every prime:
* If \(q\nmid C\), enumerate \(a\) square and \(b\) arbitrary in \(\mathbb F_q\) with \(a^2+b^3=sC^{23}\). The trace of one of these smooth fibers must equal \((d/q)a_q(E_0)\) modulo 23.
* If \(q\mid C\), \(a\) and \(b\) are units and the reduced cubic has double root \(r=a/b\) and \(b=-r^2\). The tangent slopes have squares \(3r\), so the split sign is \((3r/q)=(-3/q)\) because \(a\) is a square. The residual representation is unramified at \(q\): the model is minimal multiplicative with discriminant valuation \(23v_q(C)\), since \(c_4=-144b\) is a unit. The Tate representation therefore gives trace \((-3/q)(q+1)\) modulo 23. This must equal \((d/q)a_q(E_0)\) modulo 23.

The [exact replay](../research/check-beal-fns-3423.mjs) point-counts the seven published Weierstrass models directly using the quadratic discriminant in \(y\). It enumerates all trace rows and all 19,748 signed bases against the 56 twists, without computing modular-form spaces or coefficient-field embeddings. The only surviving base values are \(64,729,4096\), for each sign. All three are sixth powers.

In fact no sixth-power base can occur, for any odd prime exponent in this signature pattern. Write \(C=D^6\), \(D>1\), and set \(x=-b/D^{2p}\), \(y=a/D^{3p}\). The point lies on \(y^2=x^3+s\), and \(x\) is nonintegral by primitivity. Both curves \(y^2=x^3\pm1\) have rank zero: shifting their rational two-torsion to \(0\) gives \(y^2=u^3\mp3u^2+3u\), with 2-isogenous curves \(y^2=u^3\pm6u^2-3u\). In the standard rational 2-isogeny descent, the first squareclass image is \(\{1,3\}\), since \(u\ge0\). The second contains \(1,-3\); the only other pair would include \(-1\), whose quartic is \(N^2=-U^4\pm6U^2V^2+3V^4\) with coprime \(U,V\). Reducing modulo 3 forces \(3\mid U,N\) and then gives valuation exactly one on the right, impossible. The product of the image sizes is four, hence rank zero. Lutz–Nagell makes the coordinates of every finite rational point on the original integral short models integral. This excludes the three surviving bases.

Combining the exact height, trace and rank-zero arguments closes all three orientations with no GRH input. This corroborates the [earlier claimed closure](https://isitsolved.com/journal/2611.00461/the-modular-method-for-beals-3-4-p-with-the-base-fixed) by a different, smaller calculation.


### 6.209. The same Baker program closes \(\{3,4,19\}\) and \(\{3,4,17\}\)

**Theorem.** Under Baker's explicit abc inequality for \(X>2\), no primitive positive solution has exponent multiset \(\{3,4,19\}\) or \(\{3,4,17\}\). No GRH assumption is used.

The same directed interval test as §6.207 gives common bounds on the base \(C\) of the \(p\)-th power of \(6,199,999\) for \(p=19\) and \(2,999,999,999\) for \(p=17\). When the largest term is \(C^p\), the respective bounds sharpen to \(4,019,999\) and \(1,829,999,999\), though we use the common bounds. The [exact height certificate](../research/check-beal-baker-3417-3419-cutoffs.mjs) verifies all \(k\le63\) and \(k\le70\) in the two cases. As before enumerate the signed equation \(a^2+b^3=s C^p\), \(a\) square, with one rational comparator and one twist throughout. We omit \(6\mid C\) by [Freitas–Naskręcki–Stoll, Corollary 3.2](https://www.mathe2.uni-bayreuth.de/stoll/papers/genfermat-final.pdf), independently of the trace sieve. Their Lemma 2.3 and Proposition 2.4 apply also at these exponents.

For \(p=19\) the [exact trace sieve](../research/check-beal-fns-3419.mjs) through 127 leaves only \(64,729,4096,262144,531441\), all sixth powers, for either sign, and \(9,3^{14}\) for the positive sign.

For \(p=17\) the [exact trace sieve](../research/check-beal-fns-3417.mjs) compresses the large interval by Chinese remaindering. For each fixed sign and comparator, its allowable residues modulo a prime \(q\) come from §6.208. Order the primes through 127 by the fraction of surviving residues for this comparator. At each node of the enumeration, a residue \(r\bmod M\), \(0\le r<M\), stands for its entire class in the interval. For every allowable residue \(v\bmod q\), retain its unique lift
\[
           r+M\bigl((v-r)M^{-1}\bmod q\bigr)\pmod{Mq}
\]
unless its least nonnegative representative exceeds the bound. Once \(M\) exceeds the bound there is at most one base in the class, so test that base against the remaining primes. Thus no class is discarded by a density approximation. The replay visits 3,114,289 nodes, leaving 317 signed bases after primes through 127. Of these, 17 are signed sixth powers or positive even powers of three. Further tests through 277 exclude all other 300 signed bases. Each modulus in the Chinese-remainder calculation is bounded by the initial height cap times 127, so the integer operations used there are exact even in the machine integer range of the replay.

Sixth powers are already ruled out by the rank-zero descent in §6.208. For the remaining positive even powers of three, a separate elementary argument applies. If \(C=3^{2m}\) with \(m\ge1\), put \(W=3^{mp}\) and write \(a=B^2\). The identity
\[
                           b^3=(W-B^2)(W+B^2)
\]
has coprime odd factors if \(B\) is even. Each factor is then a signed cube, giving \(u^3+v^3=2W\) with \(u,v\) odd and prime to 3. The factor \(u^2-uv+v^2\) is odd, divides \(2W\), and has 3-adic valuation at most one: if \(3\mid u+v\), use \((u+v)^2-3uv\), and otherwise the factor is a unit. Consequently it is at most 3. This implies \(u^2+v^2\le6\), incompatible with \(u^3+v^3=2W\). If \(B\) is odd, the two halves \((W\pm B^2)/2\) are coprime, of opposite parity, and four times their product is \(b^3\). The even half is twice a signed cube and the odd half a signed cube, so \(2u^3+v^3=W\) with \(u,v\) prime to 3. Reduction modulo 9 is impossible because the cubes are each \(\pm1\). This excludes every remaining base at both exponents.


### 6.210. The entire cubic–quartic tail closes under Baker

**Theorem.** Under Baker's explicit abc inequality for \(X>2\), no primitive positive solution has exponent multiset \(\{3,4,p\}\) for any prime \(p\ge17\).

The preceding sections cover \(17,19,23\). For all \(p\ge23\), we have the single bound \(\log R\le(173/276)\log X\), since the reciprocal sum decreases with \(p\). We can therefore use the argument of §6.207 with \(d=0\) and fixed \(\sigma=173/276\). The [exact height replay](../research/check-beal-baker-34p-uniform.mjs) verifies \(X<13442^{23}\), uniformly in \(p\), by the same 59 directed inequalities, using \(23\log(13442)\) as the common log-height threshold. Its worst margin is positive at \(k=36\).

If \(C\ge2\) is the base of the \(p\)-th power then \(2^p\le C^p\le X\). The [uniform exact replay](../research/check-beal-fns-34p-large.mjs) enumerates all primes \(p\ge29\) and all \(C\ge2\) satisfying \(C^p<13442^{23}\), using integer power comparisons. This is a finite exhaustive table, not a prime progression heuristic. Omit \(6\mid C\) as in §6.209, all sixth powers as in §6.208, and the positive signed even powers of three as in §6.209. The remaining 6,992 signed base tests over 56 prime exponents give no comparator and twist surviving all primes through 127 (omitting the residual prime). The point-count tables themselves are integral and reused before reduction at the varying residual prime. Freitas–Naskręcki–Stoll, Lemma 2.3 and Proposition 2.4, apply for every \(p\) considered. Together with the exact cutoff, this proves the theorem without relying on separate fixed-exponent searches for 29, 31 or larger exponents.

**Scope of the smaller residual cases.** Jaswal's [October 2026 preprint, Theorem A](https://manvirjaswal.github.io/papers/x2-y3-zn/jaswal-generalized-fermat-2-3-n.pdf) gives a separate, stated GRH-free classification for \(p=11,17,19\) in the larger \((2,3,p)\) problem. Its implication for \(\{3,4,11\}\) is immediate: use the same signed equation \(a^2+b^3=c^{11}\) with \(a\) a square and \(|c|>1\), whereas the classified solutions all have \(c\in\{0,\pm1\}\). This is an external preprint input, not a replay of its descent in this repository. For exponent 13, Jaswal's Theorem D needs only that the class numbers of four specific degree-56 fields are prime to three, not the general GRH as a separate input at every step. That remaining arithmetic condition is currently justified there using GRH and is not assumed in the Baker-only theorem above.


### 6.211. A certified cubic–quintic height gate and small-case exhaustion

**Theorem.** Under Baker's explicit abc inequality for \(X>2\), the signatures \(\{3,5,17\},\{3,5,19\},\{3,5,23\}\), and \(\{4,5,7\}\) have no primitive positive solutions, in any orientation.

Use the orientation-sensitive Baker function \(F_k\) of §6.207. In this application the endpoint for \(z=\log X\) is the greater of the height threshold and \((\log P_k+d)/\sigma\). If its derivative is nonnegative there, test that endpoint; otherwise use the exact stationary minimum. Specifically \(w=\sigma z-d>0\) gives
\[
 F_k=\frac{1-\sigma}{\sigma}w+\frac d\sigma-\log(6/5)
                        -k\log w+\log(k!).
\]
Its unconstrained minimum is attained at \(w=k\sigma/(1-\sigma)\); its value follows by inserting this rational number into the displayed formula. This handles small thresholds without erroneously assuming the endpoint test is monotone. As before replace \(d\) by a directed lower bound, which weakens the exclusion, and use the exact upper and lower logarithm enclosures throughout. The a priori bound \(X<2^{101/2}R^{29/20}\) bounds \(k\) via the primorial, independently for each signature.

The [height certificate](../research/check-beal-baker-quintic-heights.mjs) proves the following common thresholds:
\[
\begin{array}{c|c}
\text{signature}& X\text{ strictly below}\\ \hline
\{3,5,23\}&2^{23}\\
\{3,5,19\}&10^{18}\\
\{3,5,17\}&10^{25}\\
\{3,5,13\}&10^{51}\\
\{4,5,7\}&10^{23}\\
\{3,5,11\}&10^{85}
\end{array}
\]
The first bound contradicts \(X\ge2^{23}\), so no enumeration is needed for \(\{3,5,23\}\). The bounds for \(\{3,5,13\}\) and \(\{3,5,11\}\) are height gates only.

For the other three rows in the theorem the [exact exhaustion](../research/check-beal-baker-quintic-small.mjs) takes positive absolute bases \(B,C\ge2\) of the fifth and remaining powers. For the cubic rows use the signed equation \(A^3=s C^p-B^5\); either sign of \(A\) is allowed, and either sign \(s\) covers every orientation. For the fourth-power row test \(A^4=s C^7+t B^5\) for the three feasible sign pairs. The cutoffs for \((B,C)\) are respectively \((3981,8),(99999,29),(39810,1930)\). For each \(C\) and sign, enumerate allowed residues of \(B\) by requiring the resulting difference or sum to be an \(a\)-th power modulo each of several pairwise coprime moduli (\(a=3\) or \(4\)). Use the exact CRT interval tree of §6.209, and discard noncoprime pairs. Every surviving integer is checked by exact integer root comparison. The three rows require respectively \(0,16,16\) terminal root checks; none is a solution. No claim is made about the unresolved rows from a bound alone.


### 6.212. Independent exhaustion of \(\{3,5,13\}\) under Baker

**Theorem.** Under Baker's explicit abc inequality for \(X>2\), no primitive positive solution has exponent multiset \(\{3,5,13\}\), in any orientation.

The height gate in §6.211 gives \(X<10^{51}\). In the signed equation \(A^3=sC^{13}-B^5\), with \(s=\pm1\), this gives \(2\le B\le 15\,848\,931\,924\) and \(2\le C\le8376\), by exact integer power comparisons. Fix \(C\) and \(s\). For each modulus \(q\), a necessary condition on \(B\bmod q\) is that \(sC^{13}-B^5\) be a cube modulo \(q\); in addition \(q\mid B,C\) is forbidden by primitivity.

First enumerate the admissible residues \(r\bmod M\) by exact CRT with moduli \(9,7,13,19,31,37,43\); here \(M=767\,484\,081\). Every integer in the interval with this residue is \(r+Mt\), with \(0\le t\le20\). For each additional prime \(q\), form a bit mask whose bit \(t\) is set precisely when the residue \((r+Mt)\bmod q\) passes the cube test. Intersect these masks, then discard values outside the interval and those not coprime to \(C\). In particular a whole residue class can be cut at once; no actual integer cube root is taken on those classes. Every surviving signed pair is checked by a separate exact integer cube test, including the condition \(|A^3|<10^{51}\).

The [CRT and bit-mask replay](../research/check-beal-baker-quintic13.cpp) processes \(16\,750\) signed base classes and \(11\,626\,850\,484\) wheel residues. It leaves \(1\,335\) pairs. The [Python verifier](../research/check-beal-baker-quintic13.py) compiles and repeats the whole enumeration, compares it with a direct two-million-pair control rectangle, verifies the full transcript hash, and checks all \(1\,335\) cube candidates with unbounded integers. There are no solutions. This gives a separate CPU proof of the case previously reported by the [round-three bounded search](https://isitsolved.com/journal/2611.00198/beals-conjecture-open-version-10-corrections-after-review) at a larger height.


### 6.213. An exact reciprocal gate and the remaining Baker implications

Under the corrected Baker inequality for \(X>2\), every proposed primitive Beal counterexample satisfies \(X<R^{7/4}\). Here is a short independent check in the needed range. The general estimate in §6.206 proves this as soon as \(\log R\ge117\). For smaller \(\log R\), use \(k\ge3\) (the bases are pairwise coprime and bigger than one) and \(\log R\ge\log P_k\). Then \(k\le32\). On this interval, to compare Baker to \(R^{7/4}\), take the minimum over \(L\ge\log P_k\) of
\[
            \frac34 L-\log(6/5)-k\log L+\log(k!).
\]
The minimum is at \(\max(\log P_k,4k/3)\). The [exact interval certificate](../research/check-beal-baker-normalized-gate.mjs) verifies strict positivity. Therefore a counterexample has reciprocal exponent sum strictly greater than \(4/7\).

Normalize each exponent to 4 or an odd prime dividing it. Removing the infinite forms \(\{3,3,n\},\{3,4,n\},\{3,5,n\}\) from the reciprocal gate leaves exactly
\[
  \{3,7,7\},\quad
  \{4,4,c\}\ (c\in\{4,5,7,11,13\}),\quad
  \{4,5,5\},\quad \{4,5,7\},\quad \{5,5,5\}.
\]
Indeed if the least exponent is at least five, the only survivor is \(5,5,5\); with least exponent four one has second exponent four or five; with least exponent three and second exponent at least seven one must have \(7,7\). The divisibility reduction preserves positivity, the actual terms, and their common prime divisors. This enumerates the reciprocal gate without any search over primitive triples.

For the standard solved rows we use the conditional reduction of [Laishram–Shorey, Theorem 4 and §8 in the arXiv version](https://arxiv.org/abs/1112.2461), applied only to the normalized signatures and only with \(X>2\); their proof uses the Baker bound after removing unit bases. Our own \(\{4,5,7\}\) exhaustion does not depend on a solved-table entry for that row. The two-cube family has the separate proof of §6.206. The reduction leaves the cubic–quartic prime signatures and the cubic–quintic prime signatures \(7\le p\le23\). The signed cubic–quartic fifth-power case is covered by [Siksek–Stoll](https://arxiv.org/abs/1103.1979), and the signed \(\{3,4,7\}\) case follows from [Poonen–Schaefer–Stoll, Theorem 1.1](https://arxiv.org/abs/math/0508174), since its classified nonzero solutions of \(a^2+b^3=c^7\) have no square \(|a|\).

The independent sections above now close the entire upper parts of both families: \(\{3,4,p\}\) for prime \(p\ge17\), and \(\{3,5,p\}\) for prime \(p\ge13\) (for \(p\ge29\) the reciprocal gate alone suffices). Thus **under Baker**, the only obligations not met by this chain are \(\{3,4,11\}\), \(\{3,4,13\}\), \(\{3,5,7\}\) and \(\{3,5,11\}\). Jaswal's stated GRH-free classification for the first of these is recorded in §6.210; it is a separate preprint input, not a reconstruction in this repository. For \(\{3,5,7\}\) there are two recent claims ([Chocian](https://arxiv.org/abs/2609.26996), [Jaswal](https://manvirjaswal.github.io/papers/x5-y3-z7/)), whose field-classification and subsequent computational arguments have not been independently replayed here. Neither is used as an unlabelled premise. For the completed chain that uses named preprint inputs, see [§6.230](#6230-the-terminal-signature-and-beal-under-bakers-explicit-abc-conjecture).


### 6.214. Baker also bounds the repeated prime factors of the bases

Let \(A,B,C\) now denote the three bases, and set
\[
             \Delta=\frac{ABC}{\operatorname{rad}(ABC)}.
\]
This measures repeated prime factors of the **bases**, not of the powered terms. For pairwise coprime bases it is the product of \(\operatorname{rad}(D)\)-defects of the individual bases \(D=A,B,C\). For the two hard signatures the [exact certificate](../research/check-beal-baker-radical-defect.mjs) gives
\[
\begin{array}{c|c|c}
\text{signature}&\text{input exponents}&\Delta\text{ at most}\\ \hline
\{3,5,11\}&(3,5)&5\\
 &(3,11),(5,11)&6\\
\{3,4,13\}&(3,4)&1174\\
 &(3,13)&1435\\
 &(4,13)&1464
\end{array}
\]
In particular a primitive Baker counterexample of signature \(\{3,5,11\}\) would have every prime \(\ge7\) appearing to exponent at most one among its bases. In all three orientations \(v_2(ABC)\le3,\ v_3(ABC),v_5(ABC)\le2\). If the 11th power is the largest term, the primes 2 and 3 cannot *both* repeat in the bases. These constraints are necessary independently of the size of the bases.

To see the bound, put \(z=\log X\), \(w=\log R\) and \(\sigma\) equal to the reciprocal exponent sum. The exact sum of the two inputs gives \(w\le\sigma z-d_{u,v}-\log\Delta\) because \(R=\operatorname{rad}(ABC)\). Baker then implies
\[
 d_{u,v}+\log\Delta
 <\sigma\bigl(\log(6/5)+k\log w-\log(k!)\bigr)-(1-\sigma)w .
\]
The right side is strictly concave in \(w>0\). Its maximum on \(w\ge\log P_k\) is at \(w=\max(\log P_k,k\sigma/(1-\sigma))\). In the certificate we expand this domain by a directed lower bound on \(\log P_k\), giving a rigorous upper bound, and compare it to a directed lower bound on \(d_{u,v}+\log(\Delta_{\max}+1)\). The coarse height bound of §6.206 gives \(k\le53\) for the first signature and \(k\le105\) for the second. All these comparisons are strict; the worst profile has \(k=16\) and \(k=42\), respectively. This supplies prime-factorization constraints on hypothetical solutions; it does not yet exclude either signature.


### 6.215. The exact local field at 11 in the cubic–quintic degree-eleven descent

Write the signed equation as \(x^5+y^3=z^{11}\) and put \(\eta=x^5/z^{11}\). Follow [Putz, thesis Chapter 5](https://research.vu.nl/ws/portalfiles/portal/367784086/Thesis_CasperPutz.pdf#page=172), using the degree-eleven algebra cut out by
\[
           \phi(t)-\eta,\qquad \phi(t)=(3t^2+t+1)^5(1-5t).
\]
The bound of §6.214 makes every nonzero valuation at 11 **exactly one** in whichever base 11 divides. In this range one can describe the local factors directly, rather than use a general local covering search.

* **If \(11\mid x\)**, the algebra at 11 is one totally ramified field of degree 11, of discriminant exponent 11. In fact with \(w=6t+1\) the scaled polynomial is \((w^2+11)^5(11-5w)-6\cdot12^5\eta\). The constant coefficient has valuation 5 and the polynomial has a single side from \((0,5)\) to \((11,0)\), all intermediate coefficients lying strictly above it. The valuation of the root is \(5/11\). The coefficients of the powers \(1,w,\ldots,w^{10}\), after division by \(11^{\lfloor5j/11\rfloor}\) in degree \(j\), are an integral basis: their valuations have distinct fractional parts, so a rational linear combination is integral exactly when each term is integral. The basis change has index exponent 20. The polynomial discriminant has valuation \(11+8\cdot5=51\) by Putz's formula (5.2), so the field discriminant exponent is \(51-40=11\). Local irreducibility forces the rational algebra to be a field.
* **If \(11\mid y\)**, the local algebra is exactly \(\mathbb Q_{11}(\sqrt[3]{11})\times\mathbb Q_{11}(\sqrt[8]{-11})\). The constant term of \(\phi(t)-\eta\) is \(1-\eta=y^3/z^{11}\), of valuation 3. The coefficient of \(t^3\) is \(-55\) and that of \(t^{11}\) is \(-1215\). The Newton slopes are \(-2/3,-1/8\), giving one factor of degree three and one of degree eight, both totally ramified. In each factor the two endpoint terms give the power of the root up to a principal unit. This unit is a cube, respectively an eighth power, by Hensel. For degree three, \((1-\eta)/55\) has valuation 2 and its unit part is a cube in \(\mathbb Q_{11}\). For degree eight, the endpoint ratio is \(-11/243\), and \(243\equiv1\bmod11\) is an eighth power in \(\mathbb Q_{11}\). Thus the discriminant exponent is \(2+7=9\), and the rational algebra, if not a field, can only have partition \(8+3\).
* **If \(11\mid z\)** or **all three bases are units**, use respectively \(u=11t\) and the monic-up-to-unit integral polynomial \((3u^2+11u+121)^5(11-5u)-11^{11}\eta\), or the original polynomial. Modulo 11 each has a unique residue root \(T\) of multiplicity 11. In the first case \(T\) is a unit. In the second it is neither 0 nor the double residue root of \(3t^2+t+1\), since \(\eta\bmod11\) is neither 1 nor 0. In both cases the derivative at \(T\) has valuation exactly one, by differentiating the displayed polynomials. If the translated constant coefficient has valuation 1, the polynomial is Eisenstein and gives a single degree-eleven field. Otherwise the Newton polygon gives one rational root and a totally ramified tame field of degree ten (if the constant is zero, factor out the rational root first). These alternatives have discriminant exponents 11 and 9 respectively: the polynomial discriminant valuation in the Eisenstein case is 11 by (5.2) with the scaling factor \(11^{110}\) when \(11\mid z\), and the degree-ten case is tame.

The [integer replay](../research/check-beal-belyi-local11.mjs) verifies the polynomial coefficients, the Newton comparisons, and the basis index calculation. Together with [Putz, Proposition 5.19](https://research.vu.nl/ws/portalfiles/portal/367784086/Thesis_CasperPutz.pdf#page=175), the rational field or algebra is unramified outside 3, 5 and 11. The two fixed factors in the \(11\mid y\) branch constrain a global reducible algebra much more than the discriminant exponent alone. No exclusion of the remaining global fields is asserted.


### 6.216. Only two cubic fields can accompany the \(11\mid y\) branch

Continue with \(x^5+y^3=z^{11}\) and the degree-eleven algebra of §6.215. Assume Baker, \(11\mid y\), and that the rational algebra is reducible. The partition is then \(8+3\), since the two factors at 11 have degrees 8 and 3. In this branch we show that
\[
  3\cdot5\cdot11\mid y,\qquad
  K_3\simeq\mathbb Q(\sqrt[3]{55})\ \text{or}\ \mathbb Q(\sqrt[3]{605}),
  \qquad
  \operatorname{disc}(K_8)=3^5 5^6 11^7.
\]
There are further necessary local tests at 7 and 31 below. This is a reduction of the reducible branch, not an exclusion of the whole signature.

**The prime 5.** The leading coefficient of \(\phi\) has valuation one and the coefficient of degree ten is a unit. If \(5\mid z\), the negative valuation \(-11v_5(z)\) of \(\eta\) gives one Newton side of denominator 11, so the algebra is a field. Otherwise one simple rational factor comes from the root of valuation \(-1\); the ten integral roots reduce to the roots of \(Q(t)-\eta\), each with multiplicity five, where \(Q=3t^2+t+1\).

If \(5\mid x\), the two simple roots \(r_i\) of \(Q\) are in \(\mathbb Z_5\), with distinct reductions 1 and 2. At each root scale \(t=r_i+5^e s\), where \(e=v_5(x)\). The resulting degree-five cluster is either Eisenstein after translation, or has degrees \(4+1\), since the translated linear coefficient has valuation one. The second alternative requires that the normalized right side modulo \(25\) equal the normalized fifth-power unit times \(1-5r_i\). The fifth-power unit is fixed by its residue modulo 5, so this cannot hold at both distinct \(r_i\). Hence neither resulting partition, \(5+5+1\) or \(5+4+1+1\), has a subpartition of degree three.

If \(5\nmid xyz\), the reduction of \(Q(t)-\eta\) either has an irreducible quadratic factor or a double root. In the first case lift a root by \(Q(r)=\eta_0\) for the integral representative \(\eta_0\bmod5\); over the unramified quadratic field \(\phi(r)=\eta_0^5(1-5r)\) is nonrational modulo \(25\). The translated constant has valuation exactly one, so the two conjugate degree-five clusters give a single degree-ten factor over \(\mathbb Q_5\). For the double root use the polynomial in \(w\) from §6.215. The coefficient of degree ten is a unit, the linear coefficient has valuation one and the coefficients between them are divisible by 5. The integral cluster has degree ten or degrees \(9+1\) by its Newton polygon. Neither possibility with the separate rational factor admits a cubic component.

Consequently \(5\mid y\). If \(e=v_5(y)\in\{1,2\}\), at \(t=0\) the Newton polygon of \(\phi(t)-\eta\) has the sides from \((0,3e)\) to \((3,1)\) to \((5,0)\), from coefficients \(-55t^3,-594t^5\). The factors are \(\mathbb Q_5(\sqrt[3]5)\) and \(\mathbb Q_5(\sqrt5)\): the first ratio has valuation \(3e-1\equiv2\bmod3\) and its unit is a cube, and the second ratio is \(-5/54\) with square unit part. The other integral cluster \(t\equiv3\bmod5\) is Eisenstein of degree five since \(\phi(3)\equiv11\bmod25\) and \(\eta\equiv1\bmod25\). Its field discriminant exponent is five: \(\phi'\) has valuation one on its roots, the other integral factors are units at them, and the leading coefficient cancels the valuation \(-1\) of the difference from the nonintegral root. The remaining factor is rational. The cubic component therefore is either totally ramified cubic at 5 or has local factors \(\mathbb Q_5(\sqrt5)\times\mathbb Q_5\).

**The prime 3.** Rewrite using \(w=3t\):
\[
            (w^2+w+3)^5(3-5w)-3^6\eta.
\]
If \(3\mid z\), the constant has negative valuation and the sole Newton slope has denominator 11; this cannot yield a cubic component. Otherwise the cluster at \(w\equiv-1\) is a tame quintic, \(\mathbb Q_3(\sqrt[5]3)\): the quadratic has one simple root in this cluster, and the local valuation of its fifth power is \(6+v_3(\eta)\equiv1\bmod5\). The other six roots have integral \(t\), since any \(0<v_3(w)<1\) gives valuation \(6v_3(w)<6\) in the displayed product. If \(3\mid x\), translate \(t\) by \(1/5\). The quadratic then has constant \(33/25\) of valuation one and unit linear coefficient. For \(v_3(x)=1\), the six roots are one degree-six factor, with valuation \(5/6\) after translation. For \(v_3(x)=2\), the two branches at the rational root of the linear factor and at the nearby quadratic root give degrees one and five: their valuations relative to these roots are respectively 5 and \(9/5\). Neither decomposition admits a cubic component. If \(3\nmid xyz\), then \(\eta\equiv-1\bmod3\), and the integral roots reduce to an irreducible quadratic in \(t\) with multiplicity three, so all their factor degrees are even. This leaves \(3\mid y\).

Now the integral clusters are \(t=0,1\bmod3\). At 1, \(\phi(1)\equiv1\bmod27\), the translated linear coefficient has valuation one, and the cubic coefficient is a unit. The resulting factors are \(\mathbb Q_3\times\mathbb Q_3(\sqrt3)\), by the Newton polygon: the leading quadratic ratio has valuation one and square unit part. At 0, write \(\phi(t)-1=-55t^3(1+h(t))\), where \(h(3T)\in9\mathbb Z_3\langle T\rangle\). Taking the binomial cube root of \(1+h(3T)\) yields a unit in \(1+3\mathbb Z_3\langle T\rangle\); multiplication of \(T\) by this unit gives an invertible analytic change on the unit disk, by contraction. The cluster is thus the cube-root algebra of \((1-\eta)/55\), equivalent after scaling by \(y\) to the cube-root algebra of \(z\), since 55 is a cube in \(\mathbb Q_3\). If \(z\) is a local cube, this means \(\mathbb Q_3\times\mathbb Q_3(\sqrt{-3})\). Otherwise the unit cube-root polynomial becomes Eisenstein after translation and has discriminant exponent three. Hence the degree-three component has discriminant exponent 1 or 3 at 3, with quadratic local possibilities \(\sqrt3\) or \(\sqrt{-3}\) in the first case.

**Global cubic and octic fields.** The cubic component has signature \((1,1)\): \(\phi\) is strictly decreasing over the reals by its derivative and has just one real root in total. The algebra is unramified outside 3, 5 and 11 by Putz's Proposition 5.19. The cubic discriminant is therefore \(-3^a5^b11^2\), with \(a\in\{1,3\}, b\in\{1,2\}\). If \(b=1\), its quadratic resolvent is \(\mathbb Q(\sqrt{-15})\), whose completion at 5 is not \(\mathbb Q_5(\sqrt5)\), contradicting the computed split \(1+2\) type. Hence \(b=2\), and the resolvent is \(\mathbb Q(\sqrt{-3})\). Every such cubic is pure: over \(\mathbb Q(\zeta_3)\) the cyclic cubic extension is Kummer, and conjugation inverts both the cubic Galois generator and \(\zeta_3\), so its Kummer class is invariant and descends by the prime-to-three norm. The rational cube class is supported at 3, 5, 11; valuation nonzero modulo three at 3 would give a pure cubic of discriminant exponent five there, impossible. The nonzero valuations modulo three at 5 and 11 now give only \(55\) and \(605\) up to squaring the cube class. At 3 the resolvent selects \(\sqrt{-3}\) if the local cubic splits. In either case the octic complement has at 3 a tame quintic, \(\mathbb Q_3(\sqrt3)\) and a rational factor, at 5 a wild quintic, \(\mathbb Q_5(\sqrt5)\) and a rational factor, and at 11 the fixed tame octic. This gives the stated octic discriminant. Its group is \(S_8\): a transitive degree-eight group with a 5-cycle is primitive (a block system of size two or four cannot accommodate that cycle), Jordan's prime-cycle theorem gives \(A_8\), and inertia at 11 supplies an odd 8-cycle.

**Two further tame tests.** For \(K_3=\mathbb Q(\sqrt[3]{55})\) the prime 7 splits completely, and this occurs in the degree-eleven algebra only if \(7\mid y\). For \(K_3=\mathbb Q(\sqrt[3]{605})\) the prime 31 splits completely, forcing \(31\mid xy\). The [exact factor-degree replay](../research/check-beal-belyi-cubic-gate.mjs) verifies this as follows. In the good case factor \(\phi(t)-\eta\) for every noncritical residue allowed by the three power conditions. At \(q\mid x\), the two fifth-power clusters give the factorization of \(33T^{10}-11uT^5+3u^2\), plus one rational factor, by taking the norm over the two roots of \(Q\) and ignoring fifth-power derivatives. At \(q\mid y\) take the factors of \((\phi(t)-1)/t^3\) and \(-55T^3+u\); at \(q\mid z\) take \(-1215T^{11}-u\). In the three critical cases allow every nonzero unit residue \(u\); the relevant valuation is a multiple of the ramification index, and the rescaled residual equations are separable, so their factor degrees are necessary. At 7 only the cubic-input branch can have three rational factors; at 31 only the fifth- or cubic-input branch can. The unresolved step is to exclude the remaining octic fields or the degree-eleven irreducible branches.


### 6.217. Every output prime in the reducible branch lies in a restricted progression

Under the hypotheses of §6.216, let \(q\) divide the base \(z\) of the eleventh power. Then
\[
 q\equiv1\pmod{11}\quad\text{or}\quad q\equiv-1\pmod{33}.
\]
In the first case one also has \(x/(3\cdot5^9)\in\mathbb F_q^{\times 11}\). In particular the base \(z\) is odd, squarefree, and has no prime divisor smaller than 23.

Indeed \(q\ne3,5,11\) since all three divide \(y\). With \(z=q^e z_0\), rescaling \(t\) by \(q^{-e}\) gives the separable residual polynomial
\[
             T^{11}-\frac{x^5 z_0^{-11}}{-1215}.
\]
Its factor degrees must accommodate a cubic component. If \(q\not\equiv1\bmod11\), the eleventh-power map on the residue field is bijective, so there is one rational factor; on the other ten roots Frobenius has orbits of length \(\operatorname{ord}_{11}(q)\). A cubic subpartition is possible only for order two, giving type \(1+2\) for the cubic component. In the two pure cubic fields of §6.216, this type occurs only for \(q\equiv-1\bmod3\), since for \(q\equiv1\bmod3\) the binomial is split or irreducible. Thus \(q\equiv-1\bmod33\). If \(q\equiv1\bmod11\), the residual binomial splits or is irreducible, and a cubic subpartition forces it to split. Since \(-1215=-3^5\cdot5\) and 9 is the inverse of 5 modulo 11, this gives the stated residue condition on \(x\). The restrictions on \(z\) follow, using the repeated-prime budget of §6.214 for squarefreeness.


### 6.218. The entire reducible \(11\mid y\) branch is impossible under Baker

Let \(t\) be a root in the cubic field of §6.216, and set
\[
  \beta=\frac{x}{z^2(3t^2+t+1)}.
\]
Then \(\beta^5=z(1-5t)\), and substituting back gives
\[
           3\beta^{11}-11z\beta^6+33z^2\beta-25x=0.
\]
In particular \(\beta\) generates the cubic field, since it recovers \(t\). It is integral at every prime other than 3 by the leading coefficient. At 3, \(x,z\) are units since \(3\mid y\). The only negative valuation allowed by the Newton polygon of this polynomial is \(-1/5\), from the side \((6,0)\) to \((11,1)\). Such a valuation cannot occur in a cubic field completion. Thus \(\beta\) is an algebraic integer.

In every complex embedding put \(H=X^{1/55}\) and \(r=|\beta|/H\). As \(|x|\le H^{11}\) and \(|z|\le H^5\), the displayed polynomial requires \(3r^{11}\le11r^6+33r+25\). At \(r=3/2\) the reverse strict inequality holds, and each right-hand summand divided by \(r^{11}\) is decreasing. Since \(X<10^{85}<36^{55}\), all three conjugates have absolute value less than 54.

For \(D=55,605\) write \(s=\sqrt[3]{D}\) and \(d=1,11\), respectively. The order with basis \(1,s,s^2/d\) has discriminant \(-27D^2/d^2\); comparison with §6.216 shows its index divides 3. Therefore \(\beta=(a+b s+c s^2/d)/3\) for integers \(a,b,c\). Taking the Fourier combinations of the three conjugates gives \(|a|<162,\ |b|<162/s,\ |c|<162d/s^2\). We conservatively search the rectangles \((162,54,18)\) and \((162,21,28)\) in absolute value, using \(s>3,8\), respectively.

The [exact replay](../research/check-beal-belyi-cubic-height.mjs) sets \(U=3d\beta\) and computes powers in \(\mathbb Z[s]/(s^3-D)\). The coefficients of \(s,s^2\) in
\[
                3U^{11}-11z(3d)^5 U^6+33z^2(3d)^{10}U
\]
must both vanish. Eliminate \(z^2\) using the respective coefficients of \(U\). If the resulting linear coefficient is zero, check the constant and, if both vanish, solve the remaining quadratic exactly; otherwise the linear equation fixes \(z\). After changing the simultaneous signs of \(x,y,z\) if necessary, require \(z\ge2\) and \(z^{11}<10^{85}\). The two rectangles exhaust \(1\,310\,400\) and \(796\,250\) nonrational elements and leave **no** possible \(z\) passing the two coefficient tests. This rules out the entire reducible branch subject to \(11\mid y\). It does not exclude the degree-eleven field branch or the other possibilities at 11.


### 6.219. Every surviving cubic–quintic algebra is an eleven-degree field

**Theorem.** Under Baker's explicit abc inequality, a primitive solution of signed \(x^5+y^3=z^{11}\) with all three bases nonunits would give an irreducible degree-eleven algebra in §6.215.

The case \(11\mid x\) is already irreducible at 11. When \(11\mid y\), §6.218 excludes the reducible branch. In the remaining cases the local partition at 11 is either \(11\), which is already irreducible, or \(10+1\). If the rational algebra is reducible in the latter case, it must have a rational root \(t\). This would give a rational \(\beta=x/(z^2Q(t))\) as in §6.218. By the rational root theorem its denominator divides 3; if its 3-adic valuation were \(-1\), the valuations of the four terms in the \(\beta\)-polynomial would give a unique minimum \(-10\) in the leading term. Thus \(\beta\) is an integer. The archimedean bound of §6.218 applies again, giving \(1\le|\beta|\le53\).

Normalize \(z>0\). The [exact residue exhaustion](../research/check-beal-belyi-rational-height.mjs) tests all these 106 possibilities for \(\beta\). Set
\[
        N=3\beta^{11}-11z\beta^6+33z^2\beta.
\]
Use \(2\le z\le55\,000\,000\), a conservative integer cap from \(z^{11}\le X<10^{85}\). The CRT rows require \(25\mid N\) and \(25^5z^{11}-N^5\) to be in \(25^5\) times the cube image modulo each remaining modulus. Each row uses an explicit complete residue set, so no putative solution is lost. For the surviving integers check \(x=N/25\), primitivity, height and the signed integer cube. The replay visits \(19\,768\,176\) CRT nodes, leaving 39 modular terminal candidates and two exact cube checks, both negative. This rules out the rational quotient and finishes every reducible case. No exclusion of the irreducible eleven-degree fields is asserted.


### 6.220. The irreducible field is symmetric or one of ten fixed pure fields

Under the hypotheses of §6.219, write \(K\) for the degree-eleven field and \(G\) for the Galois group of its normal closure. Then either \(G=S_{11}\), or
\[
           30\mid z,\qquad K\simeq\mathbb Q(\sqrt[11]{3\cdot5^j})
                         \quad(1\le j\le10).
\]
The following proof uses the local restrictions on the algebra, not a number-field database census.

The discriminant squareclass is \(-11\), by the polynomial discriminant in [Putz, (5.2)](https://research.vu.nl/ws/portalfiles/portal/367784086/Thesis_CasperPutz.pdf#page=175). In the [classification of transitive groups of degree eleven](https://oeis.org/A000637/a000637_1.pdf#page=47), the only groups with odd permutations are \(D_{11}\), \(C_{11}\rtimes C_{10}\), and \(S_{11}\). In either of the first two, conjugation on the normal \(C_{11}\) gives a character \(\chi:G_{\mathbb Q}\to\mathbb F_{11}^{\times}\), and its fifth power is the sign.

**At 3.** If \(3\nmid z\), the local algebra has the tame totally ramified quintic described in §6.216 (the branch \(w\equiv-1\)); existence of this factor forces inertia to have order divisible by five. That is impossible in \(D_{11}\). It is also impossible in \(C_{11}\rtimes C_{10}\), since any order-five element maps to an order-five element of the abelian quotient \(C_{10}\), but abelian inertia at 3 has no quotient of order five. Thus in either nonsymmetric case \(3\mid z\). Then the whole degree-eleven algebra at 3 is totally tamely ramified, so its inertia is the normal \(C_{11}\). Local Frobenius acts on that inertia by cubing, or \(\chi(3)=3\bmod11\); in particular \(D_{11}\) is impossible.

**At 5.** If \(5\nmid z\), there is a rational local factor (the root of valuation \(-1\)). Thus any affine decomposition group is contained in the cyclic point stabilizer \(C_{10}\). The local alternatives in §6.216 for the unit or fifth-power input cases, and the cubic-power input computation there, give wild inertia of order divisible by five, except for the unit double-root alternative with a tame degree-nine factor. The degree-nine factor is itself impossible in an affine decomposition group. If \(5\mid |I_0|\) in that cyclic stabilizer, \(I_0\) has order 5 or 10, and \(I_1\) contains the order-five subgroup. The index of that subgroup in the permutation representation is eight (two 5-cycles and one fixed point), and the index of the order-ten subgroup is nine. The first two terms of the permutation conductor formula therefore give a discriminant exponent at least \(8+8=16\) or \(9+8/2=13\). Both contradict the bound ten from [Putz, Proposition 5.7, Table 5.8](https://research.vu.nl/ws/portalfiles/portal/367784086/Thesis_CasperPutz.pdf#page=173) for the unit coefficient triple. This forces \(5\mid z\), when the algebra is a tame totally ramified degree-eleven field and inertia maps trivially under \(\chi\).

**At 2.** If \(x\) is even, the two roots of \(Q\) are conjugate over the unramified quadratic field; scaling their fifth-power clusters gives type \(2+4+4+1\), since the order of 4 modulo 5 is two. If \(y\) is even, the simple factors of the residual polynomial \((\phi(t)-1)/t^3\) have degrees three and five at 2 ([exact check](../research/check-beal-belyi-group11.mjs)); the cubic cluster gives degrees one and two. Both partitions have a cycle length which is impossible for a cyclic subgroup generated by an unramified Frobenius in the affine group: its nonidentity elements have only equal nontrivial cycle lengths, or are 11-cycles. Thus \(z\) is even.

**The pure fields.** In the affine case the preceding local restrictions and unramifiedness outside \(3,5,11\) show that the abelian \(\chi\) can ramify only at 11. Its order divides ten, so by abelian class field theory it is a power of the mod-eleven cyclotomic character. The power is odd by the sign, and \(\chi(3)=3\) fixes it to be one (3 has order five). Over \(\mathbb Q(\zeta_{11})\) the cyclic eleven-extension is therefore Kummer with an invariant eleventh-power class: the Galois action on the group of order eleven and on the roots of unity is the same. Norm descent in degree ten gives a rational representative \(D\); \(K\) is the corresponding pure field, since complements of order ten in the affine group are conjugate. Its class is supported at 3, 5 and 11. If \(v_{11}(D)\) is nonzero modulo eleven, replace the class by a power with valuation one. The local pure extension is then Eisenstein with discriminant exponent 21, contradicting §6.215. At 3 and 5 the valuations must be nonzero modulo eleven by total ramification. Normalizing the exponent of 3 to one leaves exactly the ten stated fields.

This is a fixed list for the nonsymmetric branch, not yet an exclusion of that list or of the symmetric degree-eleven fields.


### 6.221. The entire nonsymmetric field branch is impossible under Baker

Under the hypotheses of §6.219 the Galois group must be \(S_{11}\). To prove this, consider the ten fields \(\mathbb Q(\sqrt[11]{D})\), \(D=3\cdot5^j\), left by §6.220. For a prime \(q\equiv1\bmod11\) with \(D^{(q-1)/11}\equiv1\bmod q\), all eleven places of such a field above \(q\) have degree one. We use this to force primes to divide \(z\), rather than test candidate bases.

For \(q\notin\{2,3,5,11\}\), complete local splitting has the following necessary conditions in the three branches where \(q\nmid z\).
* If \(q\nmid xyz\), the noncritical polynomial \(\phi(t)-\eta\) must have eleven rational roots modulo \(q\) for some \(\eta\notin\{0,1\}\).
* If \(q\mid x\), the two roots \(r_1,r_2\) of \(Q\) must be rational modulo \(q\), and \(q\equiv1\bmod5\) is necessary. Scaling the fifth-power clusters shows that both residual fifth roots split only when \((1-5r_1)/(1-5r_2)\) is a fifth power modulo \(q\); the derivatives of \(Q\) enter as fifth powers and do not affect that condition.
* If \(q\mid y\), the cubic cluster must split, requiring \(q\equiv1\bmod3\), and the separable polynomial \((\phi(t)-1)/t^3\) must have eight rational roots modulo \(q\).

The reductions in the critical cases are valid because the parameter valuations are multiples of five or three, respectively, and the scaled roots are separable at this tame prime. These tests are necessary, regardless of the accompanying unit residues.

The [exact replay](../research/check-beal-belyi-pure11-split.mjs) finds for each of the ten fields a list of completely split primes at which **all three** necessary conditions are false. Every prime on that field's list consequently divides \(z\). The smallest product among the ten lists is \(397\cdot617\cdot1321=323\,577\,629\), already greater than the conservative height cap \(55\,000\,000\). This contradicts the Baker cutoff in every nonsymmetric case. It does not exclude the symmetric fields.


### 6.222. The square condition removes the 96a1 branch at exponent 13

Write \(a^2+b^3=c^{13}\) with \(a\) a square and all bases nonzero. The following reduction is unconditional. Use [Freitas–Naskręcki–Stoll, Tables 1–3, Theorem 5.1, Lemma 5.2 and §8.2](https://www.mathe2.uni-bayreuth.de/stoll/papers/genfermat-final.pdf). Their irreducibility and small-level arguments apply here and remove the CM models from the list for exponent 13. The remaining targets are symplectic twists attached to \(96a2,864a1,864b1,864c1\).

If \(3\mid c\), Table 2 gives the \(96a1\) isogeny class, and Table 3 gives row 3 or 5 at 2. Row 3 is impossible since it would require \(a\equiv2\bmod4\). Row 5 gives an exclusively symplectic match with \(96a1\) on inertia at 2 (Lemma 5.2), up to a twist unramified at 2. The 2-isogeny from \(96a1\) to \(96a2\) has multiplier 2 on 13-torsion, which is nonsquare modulo 13. Hence the local match to \(96a2\) is necessarily antisymplectic, whereas Theorem 5.1 requires the symplectic twist for that isogeny class at exponent 13. This is a contradiction. In particular the \(96a1\) case of the degree-56 class-number route is not needed for this square specialization.

For the other targets the same local table gives:
* \(864a1\): row 2 at 2 with even twist \(d\), hence \(a\equiv0\bmod4\); row 7 at 3, since row 4 would require \(a\equiv\pm3\bmod9\).
* \(864b1\): row 2 at 2 with odd \(d\), or row 6 with even \(d\); row 5 at 3, since row 3 would require \(a\equiv\pm3\bmod9\).
* \(864c1\): row 5 at 2 with even \(d\), because \(a\equiv2\bmod4\) is impossible; row 5 at 3 as above.

Apply the good and multiplicative trace tests of §6.208 at primes \(5\le q\le127,\ q\ne13\), allowing every thirteenth-power residue for \(c^{13}\). The [exact replay](../research/check-beal-3413-square-symplectic.mjs) leaves only \(864a1,d=2\), \(864b1,d=-6\), and \(864c1,d=\pm2,\pm6\) restricted further to \(d=2,-6\). In particular the residue conditions at 2 and 3 become \(a\) even and \(b\equiv7\bmod12\) in the first case, \(a\) odd and \(b\equiv6\bmod8,\ 3\mid b\) in the second, and \(a\) odd and \(b\equiv2\bmod8,\ 3\mid b\) in the third.

At the exponent prime itself, the selected trace \(a_{13}\) of the twisted comparator is respectively \(0,3,-1\). If its reduction is supersingular (trace zero), its irreducible inertia cannot match ordinary or multiplicative inertia. In the ordinary case the residual unramified quotient is unique, so in good reduction the trace modulo 13 must agree; in the multiplicative case the quotient is the split sign \(+1\), since \((-3/13)=1\) for the square Frey model. It follows at once that \(13\nmid c\) in every case. The good-fiber check then gives \(c\equiv8,1,9\bmod13\), respectively, with \(13\nmid ab\) too. No GRH or class-number hypothesis is used in this reduction. The three conductor-864 cases remain open here.


### 6.223. A relative class-group gate and its dihedral companion at exponent 13

The class-number assumption in [Jaswal, Proposition 16.4 and §§16–17](https://manvirjaswal.github.io/papers/x2-y3-zn/jaswal-generalized-fermat-2-3-n.pdf#page=101) can be weakened simultaneously for the three comparators left by §6.222. Write \(K=\mathbb Q(v_0)\), \(d=(v_0+2)^2+4\), \(F=K(\omega)\), and \(L=F(\sqrt{d(3\omega-1)})\), with \(\omega^2+\omega+1=0\). For any field here, let \(S\) mean all places over \(2,3,13\), and \(\mathrm{Cl}_S\) the ordinary class group of the \(S\)-integers. Let \(\tau\) generate \(\mathrm{Gal}(L/F)\). It suffices that
\[
  \mathrm{Cl}_S(L)[3]^{\tau=-1}=0.
\]
Indeed the valuation exact sequence is
\[
  0\longrightarrow\mathcal O_{L,S}^{\times}/\mathcal O_{L,S}^{\times3}
  \longrightarrow L(S,3)\longrightarrow\mathrm{Cl}_S(L)[3]\longrightarrow0.
\]
The projectors \((1\pm\tau)/2\) are exact over \(\mathbb F_3\). Proposition 16.4 needs only the minus part of the middle term to come from the already certified \(S\)-unit basis, not vanishing of the plus part, or even of all the ordinary class-group 3-torsion. Thus this condition gives exactly the Selmer input to the preprint's subsequent argument, separately for each comparator. This does not certify three vanishing statements, or replay the preprint's Selmer and Chabauty computations.

**Companion.** Put \(F'=K(\sqrt{13})\) and
\[
 M=F'\bigl(\sqrt{d(-5+2\sqrt{13})}\bigr).
\]
There is an isomorphism
\[
  \mathrm{Cl}_S(L)[3]^{\tau=-1}\;\simeq\;
  \mathrm{Cl}_S(M)[3]^{\mathrm{Gal}(M/F')=-1}.
\]
In fact the argument works on the full odd-primary parts for every choice of \(S\) pulled back from \(K\). To see it, set \(\delta=d(3\omega-1)\) and let \(u^2=\delta,\ v^2=\bar\delta,\ uv=d\sqrt{13}\). The product \(\delta\bar\delta=13d^2\) is nonsquare in \(F\), since \(K\) has no quadratic subfield and hence \(\sqrt{13}\notin K(\sqrt{-3})\). Neither factor is square in \(F\), by taking its norm to \(K\). Thus \(N=F(u,v)\) is dihedral of degree eight over \(K\). Take \(r:\omega\mapsto\bar\omega,(u,v)\mapsto(v,-u)\); take \(s\) fixing \(F,u\) and negating \(v\). The adjacent reflection \(j=rs\) fixes \(u+v\), whose square is \(d(-5+2\sqrt{13})\). Hence \(L=N^{s}\), \(M=N^{j}\), and \(F,F'\) are obtained by additionally fixing \(r^2\).

Extension and norm identify the odd-primary class groups in fixed fields with the corresponding invariant subgroups, since the intervening degrees are powers of two. Work in the negative \(r^2\)-subgroup of the class group of \(N\). For an \(s\)-fixed element \(x\), \(jx=rx\) and \(srx=r^{-1}x=-rx\). Thus \(P_sP_jx=x/2\), where \(P_t=(1+t)/2\); switching reflections gives \(P_jP_sy=y/2\) on the \(j\)-fixed subgroup. These two projections provide the claimed isomorphism, with the factor of two in the inverse. The argument does not identify the two full class groups.

**Which field is smaller?** The permutation representations over \(K\) for the adjacent reflections decompose as \(1+\chi_F+\rho\) and \(1+\chi_{F'}+\rho\), with the same two-dimensional representation \(\rho\). Indeed the subspace pulled back from the two blocks gives the quadratic character, and the negative central eigenspace is the standard two-dimensional representation of the dihedral group (trace zero on reflections, and \(r^2=-1\)). The [conductor–discriminant formula for the quartic permutation representation](https://ems.press/content/serial-article-files/32570#page=11) therefore gives
\[
 \frac{|\operatorname{disc}M|}{|\operatorname{disc}L|}
 = \frac{\mathrm N_{K/\mathbb Q}\mathfrak d_{F'/K}}
        {\mathrm N_{K/\mathbb Q}\mathfrak d_{F/K}}.
\]
The powers of \(|\operatorname{disc}K|\) cancel in the quotient. Both quadratic extensions are unramified above 2 and outside \(3,13\); at 3 the \(13\) extension splits, and at 13 the \(-3\) extension splits. At the respective ramified rational prime, base change to a completion of \(K\) gives relative discriminant exponent one exactly for odd ramification index. Thus the quotient is \(13^{b_{13}}/3^{b_3}\), where \(b_\ell=\sum_{\mathfrak p\mid\ell,\ e_{\mathfrak p}\ {\rm odd}}f_{\mathfrak p}\).

For all three fields \(K\), the \((e,f)\) profile at 3 is \((2,1),(6,1),(3,2)\). At 13 it is \((14,1)\) for \(864a1\) and \((1,1),(13,1)\) for \(864b1,864c1\). Here is an exact certificate for these profiles. In Jaswal's monic \(G_{j_E}\) of §16.1, the reduction mod 3 has factors \(v^2(v+1)^6(v^2+v-1)^3\). For \(864a1,864b1\) the initial edges after shifting by \(12,-1,6+7t\) are of lengths \(2,6,3\) and heights \(5,5,5\), with \(t^2+t-1=0\) in the unramified quadratic extension. For \(864c1\), shifts \(0,-1,t\) give the same lengths and heights \(1,1,1\). In each case the heights are coprime to the lengths, forcing the ramification index equal to the full length in each cluster. At 13 the reduction is \((v-1)^{14}\), \((v-1)(v-4)^{13}\), or \((v-1)(v-11)^{13}\) respectively. The constant term after shifting to the repeated residue has valuation one in every row, giving the indicated index. The [exact coefficient replay](../research/check-beal-3413-dihedral-gate.mjs) verifies those factorizations and edges.

Consequently \(M\) has one ninth of the discriminant of \(L\) for \(864a1\), but \(13^2/9\) times the discriminant for the other two. Thus smaller discriminant is a reason to try the companion for \(864a1\), not to substitute it indiscriminately. Also \(K\) has two real embeddings, since complex conjugation fixes exactly the two eigenlines in \(E[13]\). At a real embedding \(d>0\) and \(-5+2\sqrt{13}\) has opposite signs at the two real extensions to \(F'\); hence \(M\) has signature \((4,26)\), compared with \(L\)'s \((0,28)\). The class-group gate remains unchecked without GRH; a smaller discriminant alone does not provide a generation certificate.


### 6.224. A degree-126 discriminant-and-splitting test for the remaining 3-class gate

Keep the notation of §6.223, and put \(D_T=|\operatorname{disc}T|\) for an absolute discriminant. Nonvanishing of the remaining obstruction forces a field \(P/K\) of degree nine, with
\[
 [P:\mathbb Q]=126,\qquad \operatorname{sig}(P)=(6,60),\qquad D_P=D_KD_LD_M.
\]
It is unramified over \(K\) outside \(2,3,13\). Moreover the exact ideal relations already supplied by [Jaswal, Proposition 16.5](https://manvirjaswal.github.io/papers/x2-y3-zn/jaswal-generalized-fermat-2-3-n.pdf#page=102) impose specific splitting on \(P\), without using the GRH-dependent *generation* step of that proposition. This gives a discriminant test rather than a full class-group computation. The numerical exclusion by this test is not established here.

**Construction and conductor.** The odd-primary correspondence of §6.223 gives a nonzero negative-central component in \(\mathrm{Cl}_S(N)/3\). On this component the action of \(D_4=\langle r,s\rangle\) is a direct sum of the standard two-dimensional module over \(\mathbb F_3\). For example \(r\) interchanges the positive and negative \(s\)-eigenspaces because \(r^{-1}=-r\), and \(r^2=-1\); a choice of basis in the positive eigenspace and its images under \(r\) gives the individual copies. Choose one such quotient \(V\). The \(S\)-Hilbert class field quotient gives a Galois extension \(H/K\), with \(H/N\) everywhere unramified and all primes over \(S\) splitting completely in \(H/N\). Equivariance of the Artin map gives the specified action on \(\operatorname{Gal}(H/N)\). By Schur–Zassenhaus the group is \(V\rtimes D_4\), and \(P\) is the fixed field of a complement. The permutation representation of \(P/K\) is the affine action on \(V\).

There are two orbits of size four on the nontrivial characters of \(V\): axes and diagonals. Denote the two corresponding complex summands by \(W_s,W_j\). The stabilizers of the character *lines* give \(F\) and \(F'\); each pairs a character with its inverse. Over \(F\), this pair induces the two-dimensional \(S_3\) representation from a nontrivial order-three character of \(L\), and over \(F'\) the other pair does the same from \(M\). More explicitly, on the axis orbit, the line stabilizer is \(\langle s,r^2\rangle\) and the stabilizer of the chosen character is \(\langle s\rangle\), on which that character extends trivially across the reflection. The diagonal has the same description with \(j\). Both characters are unramified at every finite prime: restriction of the class field character from \(N\) to \(L\) or \(M\) has this property since \(N/L\) and \(N/M\) have degree two, so no order-three inertia can be killed by those base changes. The [induction formula for the Artin conductor](https://ems.press/content/serial-article-files/34041#page=39) now gives \(\mathfrak f_K(W_s)=\mathfrak d_{L/K}\) and \(\mathfrak f_K(W_j)=\mathfrak d_{M/K}\) directly, inducing the unramified characters from \(L\) and \(M\). Including the trivial summand proves the discriminant identity. In each real embedding of \(K\), complex conjugation restricts to a diagonal reflection in \(D_4\) since it has no fixed points in the \(L\)-action and two in the \(M\)-action. Its affine action fixes three points in \(V\) (the order is two, so it is conjugate by a translation to the linear action). Hence \(P\) has six real embeddings.

**Local input for a certificate.** The exact norms of \(d\) are \(2^6 3^{10}13,\ 2^{12}3^{10}13,\ 2^{12}3^2 13\), respectively for \(864a1,864b1,864c1\). These follow by reducing \(G_{j_E}\) modulo \(v^2+4v+8\) and taking the quadratic norm. The norm of \(3\omega-1\) is 13; thus \(N/K\) is unramified outside \(S\). Above \(S\) the decomposition groups of \(H/K\) project isomorphically to those of \(N/K\), because \(H/N\) splits there. They are conjugate into a complement. Consequently the entire local algebra of \(P/K\) there is determined by the nine-point \(D_4\)-action, including wild inertia.

For a prime \(\mathfrak p\notin S\) of \(K\), write \(h\) for the conjugacy class of its Frobenius in \(D_4\). A representative \(g\) of Frobenius in \(H/K\) acts affinely on \(V\). Let \(m\) be the order of \(h\). Then \(g^m\) is a translation by some \(w\in V^h\). If \(w=0\), \(g\) is conjugate to its linear part by a translation: in characteristic three the \(h\)-invariant averaging projector is defined, and its kernel is \((1-h)V\). If \(h\) is a nonidentity rotation, there is no nonzero \(h\)-fixed vector, so this needs no certificate at all.

Let \(B=4931,4888,5171\) in comparator order. The preprint certifies that primes of \(L\) of norm at most \(B\) have classes of order a power of two, using checked principal-ideal identities. The following implications use those identities as external data, not the claim that these primes generate the group.
* For \(h=1\) and \(\mathrm N\mathfrak p\le B\), use a prime of \(N\) and its \(r\)-conjugate to test the two axis projections against primes of \(L\). The corresponding primes of \(L\) have degree one over \(\mathfrak p\); both \(s\)- and \(r^2s\)-projections of \(w\) vanish, so \(w=0\).
* For an axis reflection and \(\mathrm N\mathfrak p\le B\), choose the conjugate of the prime of \(N\) so \(h=s\). Its prime of \(L\) has degree one over \(\mathfrak p\) and the projection \((1+s)w/2=w\), so again \(w=0\).
* For a diagonal reflection and \((\mathrm N\mathfrak p)^2\le B\), the primes of \(L\) have degree two over \(\mathfrak p\). The projection to the axis line is injective on the diagonal fixed line, so the certificate still gives \(w=0\).

Here the projection test is extension composed with norm on ideal classes, i.e. \(1+s\) or its conjugate, and the relative residue-degree multiplier is prime to three. These rules prescribe, in particular, the local degrees for **every** prime of \(K\) of norm at most \(\lfloor\sqrt B\rfloor\). For the identity the degrees are nine ones; for \(r,r^{-1}\) they are \((1,4,4)\); for \(r^2\), \((1,2,2,2,2)\); and for either reflection, \((1,1,1,2,2,2)\). The [exact replay](../research/check-beal-3413-affine-nine.mjs) verifies the norms and all 72 affine maps. A contradiction from the discriminant and prescribed splitting would dispose of the corresponding obstruction without a GRH prime-generation certificate; no such contradiction is asserted here.


### 6.225. Frobenius-type filters for every remaining symmetric degree-eleven field

The completely split test of §6.221 extends to every Frobenius cycle type. A candidate \(S_{11}\) field can be sieved before attempting to recover large integer bases. For a signed primitive \(x^5+y^3=z^{11}\) use the generator of §6.218,
\[
 f_{x,z}(B)=3B^{11}-11zB^6+33z^2B-25x,\qquad
 f'_{x,z}(B)=33(B^5-z)^2 .
\]
This polynomial generates the same field since \(B^5=z(1-5t)\). Its discriminant is exactly \(-3^{10}5^{20}11^{11}y^6\): at \(\alpha^5=z\), \(f(\alpha)=25(z^2\alpha-x)\), and the product of the five factors \(z^2\alpha-x\) equals \(z^{11}-x^5=y^3\). Apply the discriminant–resultant identity, including the leading factor and the sign in degree eleven. In particular at \(q\notin\{3,5,11\}\) with \(q\nmid y\) the scaled monic integral polynomial is squarefree modulo \(q\), even if \(q\mid xz\). Its factor degrees are the cycle type in the field.

Here are all four branch tables over \(\mathbb F_q\); each table lists the possible types, and failure in a row excludes that divisibility branch.

* **All units.** Set \(u=x/z^2,\ w=z^{11}/x^5=z/u^5\), so \(x=u^{11}w^2,\ z=u^5w\). Substituting \(B=uT\) in \(f_{x,z}\) leaves the normalized polynomial \(f_{w^2,w}(T)\) up to the factor \(u^{11}\). The cube condition is \(u^{55}w^{10}(w-1)\) a nonzero cube. One therefore factors only \(q-2\) polynomials, with \(w\ne0,1\). For fixed \(z\bmod q\), solve \(u^5=z/w\) for each permitted \(w\). If solutions exist they differ by fifth roots of unity and hence give the same cube class; recover \(x=u^{11}w^2\).
* **\(q\mid x\)** or **\(q\mid z\)**. Use the factor degrees of \(f_{0,z}\) with \(z^{11}\) a nonzero cube, or of \(f_{x,0}\) with \(-x^5\) a nonzero cube, respectively. In the first row the scaling reduces \(z\) modulo fifth powers and in the second row it reduces \(x\) modulo eleventh powers.
* **\(q\mid y\)**. With \(u=x/z^2\) we have \(z\equiv u^5\). Modulo \(q\), scaling \(B\) by \(u\) gives \(f_{1,1}\) up to a nonzero scalar, with the single multiple root at \(T=1\) of multiplicity three. The other eight factor degrees are the degrees for the separable quotient \(f_{1,1}(T)/(T-1)^3\). To split the triple cluster, substitute \(B=u+yT\) using \(u=x/z^2\) in \(\mathbb Q_q\). Writing \(\eta=x^5/z^{11}\) gives \(f(u)=x(\eta-1)(3\eta-8)\) and \(v_q(u^5-z)=3v_q(y)\). Dividing \(f(u+yT)\) by \(y^3\) leaves constant term \(5x/z^{11}\), cubic coefficient \(275u^8\), and no other nonzero terms modulo \(q\): the linear coefficient before scaling is \(33(u^5-z)^2\) and the quadratic coefficient is \(165u^4(u^5-z)\). The resulting separable cubic is \(T^3+u^{-52}/55\), equivalent after scaling to \(T^3+u^2/55\) since the ratio of constants is a cube. Its factor degrees give the three cluster cycles by Hensel. Use all nonzero \(u\) for the unconstrained row, or \(u^5=z\bmod q\) for a fixed \(z\).

These are exact tests of **local** possibility: each listed residue pattern lifts to a primitive \(q\)-adic solution, using a unit partial derivative of \(x^5+y^3-z^{11}\); in the last row one may choose \(y\) of any prescribed positive valuation before lifting. This does not claim that compatible residues at many primes lift to an integer solution.

The [independent exact replay](../research/check-beal-belyi-s11-frobenius.mjs) compares the normalized table with direct enumeration for 4,458 unit pairs at eleven primes and certifies the following filters. At 2, the type \(1+2+4+4\) forces \(x\) even, \(1+2+3+5\) forces \(y\) even, and \(1+10\) forces \(z\) even. The subsequent six fingerprints force the indicated prime to divide \(z\):
\[
\begin{array}{c|l}
q &\text{cycle type}\\ \hline
23,67,89 & 1^{11}\\
37 & 1+5+5\\
43,109 & 1+2+2+2+2+2
\end{array}
\]
Any five give a divisor of \(|z|\) at least \(218\,204\,059\), beyond the Baker cap \(55\,000\,000\). The four at \(43,67,89,109\) force \(|z|=27\,948\,581\), since twice the product is above the cap. A candidate field with that fingerprint and type \(1+10\) at 2 is therefore already excluded. These criteria are applicable to arbitrary degree-eleven field candidates; they do not supply a complete \(S_{11}\) field census or exclude the remaining branch on their own.


### 6.226. Exact discriminants and a limitation of the short explicit-formula test

There is a correction to the discriminant quotient in §6.223: at an odd-ramification-index prime the relative quadratic discriminant exponent is one, so one counts its residue degree, **not** its full local degree. At 13 the \((1,1),(13,1)\) profile of \(864b1,864c1\) thus gives \(b_{13}=2\), not 14. Their companion fields are larger by \(13^2/9\); the factor \(1/9\) for \(864a1\) is unchanged.

Over \(K\), the two quartic equations for \(L,M\) are
\[
 X^4+5dX^2+13d^2=0,\qquad X^4+10dX^2-27d^2=0,
\]
by multiplying the quadratic conjugates of the defining square. Maximal-order arithmetic gives \(D_K=2^{18}3^{14}13^{13}\) and \(D_L=2^{84}3^{60}13^{54}\) in every row. The three \(D_M\) are \(2^{84}3^{58}13^{54+2\mathbf 1_{E\ne864a1}}\). The computation uses both relative discriminants over \(K\) and absolute discriminants of the resultant polynomials, with the displayed signatures checked independently by real-root counting. In particular the forced degree-126 field in §6.224 has root discriminant about \(103.27\) in the \(864a1\) row and \(107.56\) in the other two rows.

One can put a rigorous ceiling on what the short-support unconditional test can prove, *before* selecting its kernel. Use the [unconditional explicit formula of Poitou–Odlyzko](https://www.numdam.org/article/JTNB_1990__2_1_119_0.pdf#page=5) in the notation \(F(x)=f(x)/\cosh(x/2)\), with \(f(0)=1\), nonnegative \(f\) and nonnegative Fourier transform of \(f\). Then \(0\le f\le1\) by Fourier inversion. After dropping the zeros (whose contributions would strengthen the lower bound), the normalized lower-bound expression contains the constant \(\gamma+\log(4\pi)+r_1/n\), two nonpositive archimedean corrections, a nonpositive pole term where applicable, and a prime contribution. One prime ideal of norm \(Q\) contributes at most \(4\log Q/[n(Q-1)]\), even allowing all its powers, since \(f\le1\).

For the hypothetical field \(P\) in §6.224, its explicitly known local coefficients are bounded by those of \(\zeta_K\zeta_L\zeta_M\). At \(S\) they agree, since the decomposition group lands in a complement. Elsewhere the affine action has at most as many fixed points as the linear action for each power of Frobenius: a nonempty affine fixed set is a translate of the linear one. The linear action has the three orbits corresponding to \(K,L,M\). Thus with support in \([-\log B,\log B]\) the **optimistic** prime ceiling can use the entire \(K,L,M\) table up to \(B\), even granting all primes the best possible coefficients. For the direct cubic Hecke character over \(L\) with all primes of norm at most \(B\) certified, take the same ceiling over \(L\) alone. The table gives upper bounds for the lower-bound expressions and separate lower bounds for the required log root discriminants, rounded outward:
\[
\begin{array}{c|cc|cc}
 & \text{direct ceiling} & \log \operatorname{rd}(L)\text{ lower}
 & \text{degree-126 ceiling} & \log \operatorname{rd}(P)\text{ lower}\\ \hline
864a1&4.032&4.690&4.332&4.637\\
864b1&3.997&4.690&4.349&4.677\\
864c1&4.061&4.690&4.351&4.677
\end{array}
\]
The ranges fail to overlap in all three rows. This rules out a short-support choice within this class of unconditional kernels, even with its prime terms overestimated and all penalties omitted. It does not rule out a longer-support test for \(P\) that uses additional local information, a lower bound for the contribution of zeros, or a different class-field certificate.

In the direct Hecke test there is a stronger work estimate. For primes of norm \(Q>B\) not known to be trivial on the order-three character, powers divisible by three give coefficient one for free, whereas for other powers the real part may be \(-1/2\). The free powers contribute at most \(8/B\) in normalized units: there are at most \(n\) ideals of a given norm, and \(\log Q/(Q^3-1)<2/Q^2\). Any additional prime on which triviality is proven contributes at most \(4\log B/[n(B-1)]\) by monotonicity of \(\log Q/(Q-1)\). Even granting all these upper estimates, the test would need triviality at at least \(5336,5570,5312\) more prime ideals for the three comparators, respectively. These are counts of ideals that would have to be covered, not a requirement for separate computations per ideal; an argument covering whole families could meet them.

The [PARI prime table](../research/check-beal-3413-poitou-data.gp) uses maximal orders and all rational primes up to \(5171\). The [rational replay](../research/check-beal-3413-poitou-ceiling.py) verifies the ceilings with the positive logarithm series and a geometric tail, not floating-point comparisons. The existing preprint certificates below \(B\) are not independently replayed in this step; the ceiling grants even their full claimed benefit.


### 6.227. The entire modularly reducible branch at signature \((3,5,11)\) is impossible under Baker

This is a route independent of the degree-eleven field census. Use \(x^5+y^3=z^{11}\) in signed primitive form and let \(A\) be the Jacobian of
\[
 V^2+V(U^3+x)=2xU^3+3yU+x^2,\qquad
 (2V+U^3+x)^2=U^6+10xU^3+12yU+5x^2.
\]
Let \(K=\mathbb Q(\sqrt5)\) and let \(\bar\rho_{\mathfrak l}\) be its real-multiplication representation at either prime \(\mathfrak l\mid 11\) of \(K\). **The representation is absolutely irreducible for any Baker counterexample of this signature.** Thus under the stated local and modular inputs the counterexample must give a Hilbert newform of weight two and level \(3^a(\sqrt5)^b,\ a,b\in\{2,3\}\), by [Pacetti–Villagra Torcomian, Theorem 7.8](https://arxiv.org/html/2512.17845v1#S7). The residual Hilbert newform elimination is not claimed here.

**Ray reduction.** Use the local inputs of [Pacetti–Villagra Torcomian, Theorem 2.1, the conductor results in §3 and Lemma 7.3](https://arxiv.org/html/2512.17845v1), as in the reducible case of [Chocian §6.2](https://arxiv.org/html/2609.26996v1#S6.SS2). For this plus representation the residual determinant is the cyclotomic character, it is finite flat above the residual prime, is unramified outside \(3,5,11\), and its conductor exponents at \((3)\) and \((\sqrt5)\) are at most three. We use these local inputs, not the large-image hypothesis or the main large-exponent theorem. The displayed genus-two model is the integral model for \(t=y^3/z^{11}\) of [Chen–Villagra Torcomian §3.2](https://arxiv.org/html/2509.23540v1#S3.SS2), identified with the plus motive by [Pacetti–Villagra Torcomian, Proposition 7.1](https://arxiv.org/html/2512.17845v1#S7.SS1). The action of the nonidentity automorphism of \(K/\mathbb Q\) on the real multiplication is conjugation, by [Jaswal, Proposition 2.2(c)](https://manvirjaswal.github.io/papers/x5-y3-zp/jaswal-x5y3zp.pdf#page=7).

If reducible over \(\overline{\mathbb F}_{11}\) its semisimplification is \(\psi+\chi_{11}\psi^{-1}\). At either prime above \(3,5\) the two characters have equal conductor exponents; twice either exponent is at most three. At the two split, unramified primes over \(11\), the rank-one finite-flat inertial characters are powers \(0\) or \(1\) of the mod-11 cyclotomic character. This is the degree-one case of the finite-flat character classification used in Chocian §6.2. Write the two powers for \(\psi\) as \(r_1,r_2\). The totally positive unit \(\varepsilon^8=13+21\varepsilon\), \(\varepsilon=(1+\sqrt5)/2\), is \(1\bmod 3\sqrt5\), and its residues at the two primes over 11 are 9 and 5, inverse elements not equal to one. Global reciprocity gives \(9^{r_1}5^{r_2}=1\), hence \(r_1=r_2\). Interchanging the characters if needed, \(\psi\) is unramified at 11.

The narrow ray group for \(3\sqrt5\) is \(C_4\times C_2\): the narrow class number is one (the Minkowski bound is below two and \(\varepsilon\) has norm \(-1\)), and the residue unit groups \(C_8\times C_4\), generated by \(\varepsilon\) in each factor, are quotiented by the image \((2,2)\) of the totally positive generator \(\varepsilon^2\). In particular \(\psi\) takes fourth-root-of-unity values. If it is quadratic or trivial, its four possibilities are \(1,\chi_{-3},\chi_5,\chi_{-3}\chi_5\), where \(\chi_{-3}\) is attached to \(K(\sqrt{-3})/K\) and \(\chi_5\) to \(\mathbb Q(\zeta_5)/K\). These distinct characters have the required conductor and exhaust the 2-torsion of the ray character group.

**The place above 2.** Its norm is four. Thus a reducible trace at 2 must be \(\pm5\) or \(\pm3i\) modulo 11, with \(i^2=-1\). If \(z\) is odd, either \(v_2(t)>0\) is divisible by three or \(v_2(1-t)>0\) is divisible by five. The required root of \(t\), respectively \(1-t\), is already in \(\mathbb Q_2\) by Hensel on the odd unit. The good models of Chen–Villagra Torcomian §§3.2.1–2 then have special fibers \(V^2+(U^3+1)V=1\) and \(V^2+U^3V=U\). Their point counts over \(\mathbb F_4,\mathbb F_{16}\) are \((7,31)\) and \((5,33)\); the two real-multiplication rank-two traces are respectively both \(-1\) or both \(0\). Neither is on the ray list.

If \(z\) is even the semistable special fiber in their §3.2.3 is \(V^2+(U^3+1)V=U+1\). It is geometrically irreducible: the Artin–Schreier right-hand side \((U+1)/(U^3+1)^2\) has a simple pole at \(U=1\). Its only two singularities over the algebraic closure, including checking the two smooth points at infinity, are the nodes \((u,u)\) with \(u^2+u+1=0\). Their tangent lines are conjugate over \(\mathbb F_4\) because the tangent slope equation reduces to \(w^2+w=u\), and \(\operatorname{Tr}_{\mathbb F_4/\mathbb F_2}u=1\). The normalization has genus zero and arithmetic Frobenius acts by \(-1\) on both toric directions. Accordingly the Frobenius eigenvalues in each rank-two representation are \(-1,-4\), of trace \(-5\). Comparing with the ray list shows that \(\psi((2))\) is real; in the presentation of the ray group the class of \(2\) is \((4,3)\), so a character that is real there must be even on the second generator and, by the relation \((2,2)\), also even on the first. Thus \(\psi\) is one of the four quadratic possibilities above. (The trace in fact requires the negative sign; it is harmless to keep all four.)

**Split-prime exhaustion.** At any of the rational split primes \(q=19,29,31,41,61\), suppose \(q\nmid z\). The integral model has good reduction because its discriminant is \(3^6 5^5 z^{22}\). The two rank-two traces at the conjugate places agree with the two roots of the rational trace polynomial \(T^2-aT+(b-2q)\), by conjugation on the endomorphism ring, where \(a=q+1-\#C(\mathbb F_q)\) and \(b=(a^2-(q^2+1-\#C(\mathbb F_{q^2})))/2\). Both traces would have to be \(e(q+1)\bmod11\), with the same sign \(e\) at the two places: the signs supplied by the four ray characters are \(1,\left(\frac{-3}{q}\right),e_5,\left(\frac{-3}{q}\right)e_5\), where \(e_5=1\) for \(q\equiv1\bmod5\), and \(-1\) for \(q\equiv-1\bmod5\).

For both bases nonzero reduce to a single parameter \(w=x^5/y^3\) and the model with bases \(w^2,w^3\). Indeed scaling \((x,y)\) to \((\nu^3x,\nu^5y)\) is a curve isomorphism by \(U\mapsto\nu U\), \(2V+U^3+x\mapsto\nu^3(2V+U^3+x)\), and a pair \((a,b)\) with \(a^5=b^3\) has \(\nu=a^2/b\). Retain every \(w\ne0,-1\), and also every \((0,y)\), \((x,0)\) with nonzero other entry. This covers all good classes, without needing to assume that every entry lifts to an actual solution. The [exact finite-field replay](../research/check-beal-3511-reducible-frey.mjs) checks all 523 models in these five rows and finds no case whose trace polynomial is \((T-e(q+1))^2\) for an allowed sign modulo 11. Thus each prime divides \(z\). But the dyadic test requires \(z\) even, so \(|z|\ge 2\cdot19\cdot29\cdot31\cdot41\cdot61=85\,439\,162\), contradicting the Baker cap \(55\,000\,000\). This removes the modularly reducible branch, not the irreducible branch or the signature itself.


### 6.228. The two actual exponent-11 gaps and a simultaneous ghost residue certificate

Section 6.227 is a short independent **Baker-only** proof of modular irreducibility. The repository already contains a stronger all-size route: the [reducible exclusion](../research/signature-3511-reducible-exclusion.md) and [even-output calculation](../research/signature-3511-evenz-hecke.md), the [twisted-level calculation](../research/signature-3511-output-coprime30.md), the [split-CM](../research/signature-3511-cm-split-exclusion.md) and [nonsplit-CM](../research/signature-3511-nonsplit-exclusion.md) exclusions, and the [orientation check](../research/signature-3511-ghost-orientation.md). The last two direct congruences, to the Frey specializations \(t=-1/8,9/8\), are the actual remaining obligations for \((3,5,11)\) in that chain. The earlier results retain their stated external Frey, level-lowering and computer-algebra dependencies. A list of Hilbert levels alone understates this existing reduction. For the current no-GRH Baker ledger, see [§6.230](#6230-the-terminal-signature-and-beal-under-bakers-explicit-abc-conjecture); §6.229 bypasses the class-group checks at exponent 13.

A new simultaneous consequence of the two direct ghost congruences is as follows. In signed coordinates write \(X^5+Y^3=Z^{11}\) and \(M=\max(|X|^5,|Y|^3,|Z|^{11})\). Then
\[
\begin{array}{c|l|r}
t\text{ comparator} &\text{known divisor} & \text{necessary lower bound on }M\\ \hline
-1/8 & 22\,435\,611\,279\,189\,299\mid 8X^5-Y^3 &2\,492\,845\,697\,687\,700\\
9/8 & 7\,773\,376\,734\,410\,462\,079\,881\mid 8X^5+9Y^3 &457\,257\,454\,965\,321\,298\,817
\end{array}
\]
For the first line the forced rational primes are \(19,41,59,89,151,239,379,401\); for the second they are \(19,31,61,71,101,109,139,149,199,239,281\). The bounds are well below the Baker ceiling and do not close either ghost.

Here is the arithmetic check. At each split auxiliary prime between 19 and 721 enumerate good reductions of the integral Frey sextic, using the \(w^2,w^3\) representatives of §6.227 for \(w=X^5/Y^3\) and retaining all good zero-endpoint reductions. Compute the trace sum and product by exact point counts over \(\mathbb F_q\) and \(\mathbb F_{q^2}\). Compare to the corresponding ghost, with \((X,Y)=(1,2)\) or \((-3,6)\). For every matching unordered pair, apply the existing [Kumar–Mukamel trace correspondence](../scripts/signature_3511_packet_traces.gp) to the same place over \(q\) and coefficient prime over 11. The orientation check retains any exceptional or inconsistent correspondence calculation instead of rejecting it; when used, the putative oriented trace also satisfies the exact sum and product identities from point counting. Keep the \(q\mid Z\) row if either sign of \(q+1\) at either place can produce the required trace pair. At the listed primes the remaining set is precisely the single good residue \(w=1/8\) or \(-9/8\), respectively. Multiply these independent divisibilities in \(\mathbb Z\).

The differences cannot vanish for a primitive candidate. If \(8X^5=Y^3\), primitivity at primes other than 2 forces only powers of 2 in the bases, and the 2-adic equation forces \(X=\pm1,Y=\pm2\) with the same sign. Then \(Z^{11}=\pm9\), impossible. If \(8X^5=-9Y^3\), the 3-adic valuation identity is inconsistent with \(\min(v_3(X),v_3(Y))=0\). The absolute values of the differences are at most \(9M\) and \(17M\), respectively, which proves the two bounds.

Replay using the [point counts](../research/check-beal-3511-ghost-residues.cpp) and [oriented filter](../research/check-beal-3511-ghost-residue-orient.gp). This restriction concerns both direct packets, not any arbitrary specialization that matches just one trace. It narrows the allowed arithmetic parameters without proving a rank bound for the associated Pryms. Verify the exact products by piping the oriented output into the [certificate checker](../research/check-beal-3511-ghost-residue-cert.py):

```sh
c++ -O3 -std=c++17 research/check-beal-3511-ghost-residues.cpp -o ghost-residues
./ghost-residues 721 > ghost-residues.txt
gp -fq research/check-beal-3511-ghost-residue-orient.gp | python3 research/check-beal-3511-ghost-residue-cert.py
```


### 6.229. Cubic reciprocity bypasses the class groups for the square specialization at 13

**Result.** There is no pairwise coprime nonzero integer solution to
\(A^3+C^4=B^{13}\). The argument is GRH-free **using the explicit finite S-unit and local-disc computations of [Jaswal, §§16.3–17.1 and Supplement Tables S32–S35](https://doi.org/10.5281/zenodo.23088578)**. It does not use his conditional class-number bound or assert the full classification of \(a^2+b^3=c^{13}\). The exact inputs and the scope of the replay are listed below.

After §6.222 the remaining comparators are \(864a1,864b1,864c1\). Write \(a=C^2,b=A,c=B\). For each comparator keep the fields \(F,L\) and involution \(\tau\) of §6.223, and let \(S\) denote all primes over \(2,3,13\). Let \(U\) be the minus part of the S-units modulo cubes in \(L\); let \(G=L(S,3)^-\) be the full minus group of virtual units (valuations divisible by 3 outside \(S\)). Let
\[
  D=\left(\bigoplus_{P\in S_L} L_P^\times/L_P^{\times 3}\right)^-,\qquad
  \ell:G\longrightarrow D
\]
be the simultaneous localization. On the full direct sum take the sum of the cubic Hilbert pairings, writing \(\mu_3\) additively. It is perfect, alternating, and \(\tau\)-invariant since \(\tau\) fixes \(\mu_3\). As 2 is invertible, its plus and minus summands are orthogonal and its restriction to \(D\) is perfect. For two elements of \(G\) all local symbols outside \(S\) are trivial: after a local cube adjustment both are units at a place of residue characteristic other than 3, and all archimedean places are complex. Cubic Hilbert reciprocity therefore gives
\[
                     \ell(U)\ \subseteq\ \ell(G)\
                           \subseteq\ \ell(U)^\perp .
\]

Let \(s=\#S_L-\#S_F\), the number of split \(S_F\)-places for \(L/F\). The rank difference in the two S-unit groups is \(14+s\) by Dirichlet, with no minus contribution from 3-power roots of unity: an involution fixing \(\mu_3\) acts trivially on those roots. Norm and restriction across degree 2 identify the plus part with the S-unit classes of \(F\). Thus \(\dim U=14+s\). Locally, a split place of \(F\) gives one minus summand isomorphic to the entire local cube-class space, of dimension \(2+[F_w:\mathbf Q_3]\) at \(3\) and 2 elsewhere. At a nonsplit place the minus dimension is the difference of the cube-class dimensions over the two local fields, namely \([F_w:\mathbf Q_3]\) at \(3\) and zero elsewhere. (The restriction-plus identification again follows by norm in degree 2.) Hence \(\dim D=28+2s=2\dim U\). These counts alone do not prove injectivity.

Now use **only the explicitly computed S-unit subspace** in the proof of Proposition 16.4; call its intersection with the local Kummer conditions the unit Selmer subgroup. A class in \(\ker(\ell|_U)\) lies in this subgroup, since zero is in every local Kummer image. The source's exact computations give dimensions \(2,4,2\) of this subgroup, and the same ranks for its restriction to the primes over 3, respectively. Crucially, these ranks concern the computed S-unit subgroup, not the assertion that it is the entire Selmer group: in each first-program run, the list actually used has respectively \(45,47,47\) certified S-unit generators modulo cubes, with no extra columns; the separately written unit-only runs give the same three dimensions and ranks. The S-unit property and full character ranks are separately checked. Thus \(\ker(\ell|_U)=0\), independently of any putative non-unit classes of \(G\). Consequently \(\ell(U)\) is a maximal isotropic subspace and
\[
                                \ell(G)=\ell(U).
\]
In particular a class of a global point can have no new tuple of local Kummer classes at \(S\): find its unit counterpart using this equality, and the counterpart satisfies every local Kummer condition by equality of the tuples. This does **not** make the true Selmer group equal to the unit subgroup; the actual global localization can have a kernel.

The first part of Proposition 17.4 and its finite leaf comparison need only the image at 3. The exact leaf calculation on those unit images leaves \(j\in-216+3^7\mathbf Z_3\) for \(864a1\), \(j\in-13824+3^6\mathbf Z_3\) for \(864b1\), and no leaf for \(864c1\). In the first two cases \(3\nmid c\) by the conductor row, and
\[
                        \frac{a^2}{c^{13}}=1-\frac{j}{1728}.
\]
At the two disc centers the right side is \(9/8\) and \(9\), respectively. The errors have valuations at least \(7-3=4\) and \(6-3=3\); consequently both right sides have valuation exactly 2. Hence \(v_3(a)=1\), which is impossible for \(a=C^2\). This last step avoids the global divisibility and logarithm arguments of Jaswal §§17.2–17.5, where equality of local images would not suffice. The \(96a1\) packet was removed unconditionally for this square specialization in §6.222, so the three packet exclusions exhaust the equation.

**Audit and limits.** The [source programs and data](https://doi.org/10.5281/zenodo.23088537) were inspected at the exact archive SHA-256
\(\texttt{7c7c18e4cc8e05d0bff32d420defa9deda1f17548ef671ebd68c4530495c12c6}\).
The [output and rational-identity check](../scripts/audit-beal-3413-unit-image.py) tests the two sets of finite unit-run outputs, the three exact leaf-run outcomes, and the final valuation. It is an audit of which computations are used, not a reconstruction of the original units or local-disc runs. The release manifest omits the large compact S-unit dumps and some intermediate computations; those were not independently replayed here. The proof uses the preprint's finite computations as mathematical inputs, without the GRH assumption on their class-group completeness. This is a fixed-signature written proof, not a Lean theorem and not a claim about non-square \(a\).

**Baker frontier.** Accepting the GRH-free classification inputs for \(\{3,4,11\}\) and \(\{3,5,7\}\) cited in §6.213, and the finite descent computations just specified for \(\{3,4,13\}\), the sole signature still to treat at this point of the Baker-conditional chain is \(\{3,5,11\}\). The four-signature reduction of §6.213 that uses none of those recent preprint inputs is unchanged. The final row is handled in §6.230, using its stated Frey and level-lowering inputs.

**Related work.** [The November Baker-conditional study, v10](https://isitsolved.com/journal/2611.00198/beals-conjecture-open-version-10-corrections-after-review) uses explicit height bounds and certified searches, and lists both signatures as open. [Eriksson’s December preprint, Theorem 3.2](https://airr.science/papers/ARR-2026-2VBSQVVEPW9CC9JR/) reports the overlapping exclusion of the 96a2 packet and still lists conductor-864 classes at exponent 13. The local-image argument above addresses those comparators using Jaswal’s work. No priority claim is made.


### 6.230. The terminal signature and Beal under Baker's explicit abc conjecture

**Terminal theorem.** Under Baker's explicit abc inequality for \(X>2\), the two direct modular congruences \(t=-1/8,9/8\) in §6.228 cannot come from a primitive signed solution to \(X^5+Y^3=Z^{11}\) with all three bases nonunits. Hence the full signature \(\{3,5,11\}\) is excluded under Baker, using the Frey, level-lowering and exact-level results identified in §6.228. No GRH or Prym rank assumption is used in this terminal calculation.

**Normalize and eliminate one base.** Simultaneously negating \(X,Y,Z\) preserves the signed equation. Thus take \(Z>0\). The three exponents are odd, so placing the eleventh power on the right in signed form covers every positive orientation. By §6.211 the largest of the three absolute powers is less than \(10^{85}\); in particular \(-10^{17}<X<10^{17}\) and \(2\le Z\le55\,000\,000\). The latter is a deliberately wider integer cap, verified by \(55\,000\,000^{11}>10^{85}\). Nonunits on the original positive problem follow from Mihăilescu's theorem: the consecutive nonunit powers \(8,9\) do not have both exponents at least three, and \(1+1\) is not a nontrivial perfect power.

For each prime on the corresponding list in §6.228, the oriented certificate actually gives a unique **good** value of \(w=X^5/Y^3\), not merely a divisor of a difference. It rejects the nodal alternative \(q\mid Z\), and the singleton has neither \(w=0\) nor \(w=-1\); the zero-endpoint rows were included in the replay. Hence \(XYZ\ne0\bmod q\). Solving \(X^5=wY^3\) and \(X^5+Y^3=Z^{11}\) over \(\mathbf F_q\) yields these simultaneous relations:
\[
\begin{array}{c|c|c|c}
t & d X^5 \bmod q & d Y^3 \bmod q & d\\\hline
-1/8 & Z^{11} & 8Z^{11} & 9\\
9/8 & 9Z^{11} & -8Z^{11} & 1 .
\end{array}
\]
All listed primes are prime to \(d\). In particular one can reject most \(Z\)'s **before** lifting any \(X\)'s, by requiring both a fifth-power and a cube residue at each listed prime.

**Complete search.** For each packet and each listed \(q\), tabulate for every nonzero \(z\bmod q\) all fifth roots \(x\bmod q\) in the table if the required \(Y^3\) value is a cube. At zero use the empty list. Enumerate the entire \(Z\) interval, retaining precisely the values for which no list is empty. With \(P=\prod q\), a product of the retained lists gives every allowed \(X\) class modulo \(P\), via the CRT idempotents. For each canonical residue \(r\), lift it to the full signed interval using
\[
 X=r+kP,\qquad
 k_{\min}=1+\left\lfloor\frac{-10^{17}-r}{P}\right\rfloor,\qquad
 X<10^{17}.
\]
Test \(Z^{11}-X^5\) for being a cube residue modulo each of \(9,27\) and the additional primes \(q<215\) with \(q\equiv1\bmod3\) not already in the packet list, and test \(\gcd(X,Z)=1\). These necessary conditions reject every remaining pair; no large-integer cube test is needed. This is a joint exhaustive calculation, not multiplication of independent height lower bounds or an assertion that the local representations are incompatible over each completion.

| Direct packet | CRT modulus \(P\) | \(Z\) values with nonempty lists | CRT residues summed over \(Z\) | Signed lifts | Survivors |
|---|---:|---:|---:|---:|---:|
| \(-1/8\) | 22,435,611,279,189,299 | 14,437 | 1,804,625 | 16,087,117 | 0 |
| \(9/8\) | 7,773,376,734,410,462,079,881 | 24 | 75,000 | 5 | 0 |

**Replay.** The [C++ exhaustion](../research/check-beal-3511-ghost-terminal.cpp) and [independent Python enumeration](../research/check-beal-3511-ghost-terminal.py) agree, including counts before the final filters. C++ scans \(Z\) consecutively and repeats with reversed CRT and filter orders. Python derives the prime lists from all 60 oriented output rows, enumerates \(Z\) by a two-prime CRT first, and uses Python floor division for signed lifts. The preceding point counts and oriented residue computation were rerun as well. From the repository root:

~~~sh
c++ -O3 -std=c++17 research/check-beal-3511-ghost-residues.cpp -o /tmp/beal-3511-points
/tmp/beal-3511-points 721 > ghost-residues.txt
gp -fq research/check-beal-3511-ghost-residue-orient.gp > oriented.txt
python3 research/check-beal-3511-ghost-residue-cert.py < oriented.txt
python3 research/check-beal-3511-ghost-terminal.py < oriented.txt
c++ -O3 -std=c++17 research/check-beal-3511-ghost-terminal.cpp -o /tmp/beal-3511-terminal
/tmp/beal-3511-terminal
/tmp/beal-3511-terminal 55000000 reverse
~~~

The regenerated oriented transcript SHA-256 is \(\texttt{fc2184c9df4856aba0017816e5d8e3e1544c4229a030a677c50917e45c18e050}\). The finite result was reproduced in two implementations, not yet Lean-formalized.

**Corollary: the Baker implication.** Assume Baker's explicit inequality \(\,C<(6/5)R(\log R)^k/k!\,\) on coprime positive \(A+B=C\) with \(C>2\), \(R=\operatorname{rad}(ABC)\) and \(k=\omega(R)\). In the proof chain of §6.213, use [Jaswal, Theorem A](https://manvirjaswal.github.io/papers/x2-y3-zn/) for \((3,4,11)\), [Chocian, Theorem 1.1](https://arxiv.org/abs/2609.26996) or [Jaswal](https://manvirjaswal.github.io/papers/x5-y3-z7/) for \((3,5,7)\), and the specified finite Jaswal computations with the reciprocity argument of §6.229 for \((3,4,13)\). The terminal theorem above closes the last row, \((3,5,11)\). Thus every primitive candidate is contradicted, and **Baker's explicit abc conjecture implies Beal's conjecture** in this chain. The published preprint results and computations are named inputs; not all have been independently rebuilt in this repository. Ordinary abc alone, unconditional Beal, and a kernel-checked proof of the entire chain are not claimed.
