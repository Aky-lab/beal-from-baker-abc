---
title: "Beal's conjecture follows from Baker's explicit abc conjecture"
author: "Akram Younso"
date: "8 December 2026 (corrected)"
geometry: margin=1.05in
fontsize: 11pt
colorlinks: true
abstract: |
  We give a computer-assisted implication from Baker's explicit abc conjecture to Beal's conjecture, using the cited generalized Fermat preprints and their stated finite computations. The last signature is (3,5,11). The Baker height bound and oriented residual trace restrictions reduce it to two finite congruence problems, both exhausted with zero survivors in two implementations. The proof does not assume GRH. Ordinary abc alone and unconditional Beal are not asserted. A separate theorem uses the numerical inequality c ≤ 1024 · rad(abc)^(5/4) on coprime sums of three cubefull integers, with two independent exact replays. The same inequality on all coprime sums is known false and is not assumed.
---

# Statement and proof dependencies

Let \(A+B=C\) with \(A,B,C\) pairwise coprime positive integers and \(C>2\). Write \(R=\operatorname{rad}(ABC)\) and \(k=\omega(R)\). The hypothesis in this paper is specifically
\[
  C<\frac{6}{5}R\frac{(\log R)^k}{k!}.
\]
It is Baker's explicit abc conjecture in the form used by Laishram and Shorey [1], restricted to \(C>2\).

**Theorem.** Under this hypothesis there is no primitive positive solution of \(a^x+b^y=c^z\), with \(x,y,z\geq 3\). The proof uses the literature theorems and explicit computations identified below.

Primitivity is equivalent to pairwise coprimality here: a prime dividing two bases must divide the third. The bases in a primitive positive solution are nonunits. If one input is 1, the other input and output would be consecutive nonunit powers, whose only possibility is \(8,9\) by Mihăilescu; the exponent of 9 would be 2. Two inputs equal to 1 are also impossible. Normalize each exponent to 4 or an odd prime dividing it, absorbing the remaining power into its base.

Laishram–Shorey [1, Theorem 4 and §8] reduce the normalized problem to the cubic–quartic and cubic–quintic signatures. The [detailed reduction](proof/detailed-proof.md) gives a separate exact reciprocal gate \(1/x+1/y+1/z>4/7\) and covers the two-cube family by an explicit cutoff and known small exponents, including the fourth-power case. It supplies explicit Baker height certificates and exhaustions for the larger cubic–quartic and cubic–quintic signatures. In particular the cubic–quartic family with prime exponent at least 17 and the cubic–quintic family with prime exponent at least 13 are excluded. The known classical results for the remaining standard signatures are used in their signed or positive form as appropriate; see §§6.206–6.213 of the detailed proof.

This leaves four obligations, addressed as follows.

| Signature | Input or proof |
|:---|:---|
| \((3,4,11)\) | Jaswal's GRH-free classification of \(u^2+v^3=w^{11}\) [2, Theorem A], specialized to square \(u\). |
| \((3,4,13)\) | The square specialization of the descent in [2, §§16–17], with the GRH-dependent class-number step bypassed by the local-image argument below. |
| \((3,5,7)\) | Chocian [3, Theorem 1.1] gives the signed primitive exclusion; Jaswal [4] gives a separate proof with the cited septic-field input. |
| \((3,5,11)\) | The terminal search below, with the exact modular reduction in the [supporting proof](proof/detailed-proof.md). |

# The square specialization at 13

Write \(a^2+b^3=c^{13}\) with \(a\) a square. The symplectic comparison in [5] excludes the conductor-96 packet for this specialization. In each remaining packet, use the quadratic extension \(L/F\) and its involution from Jaswal's descent. The base \(F\) contains \(\mu_3\). Let \(S\) consist of the primes above \(2,3,13\), let \(U\) be the minus \(S\)-unit space modulo cubes, and let \(G=L(S,3)^-\) be the full minus space of cube classes with valuations divisible by 3 outside \(S\). Write \(\ell\) for simultaneous localization to the minus local cube-class space \(D\) at \(S\).

The summed cubic Hilbert pairing is perfect on \(D\): the full local pairing is perfect and the involution preserves it, so its two eigenspaces are orthogonal. By Hilbert reciprocity every element of \(\ell(G)\) pairs trivially with \(\ell(U)\): away from \(S\) both entries can be represented locally by units at residue characteristic different from 3. If \(s\) is the number of split \(S\)-places of \(F\) in \(L\), the Dirichlet \(S\)-unit rank difference is \(14+s\) and the minus local dimension is \(28+2s\). The local dimension count uses two coordinates per split place, plus the total 3-adic degree \(28\). There is no minus contribution from 3-power roots of unity to the unit rank.

The explicitly computed \(S\)-unit subgroups satisfying the local Selmer conditions in [2] have dimensions and ranks of restriction at 3 both \(2,4,2\), respectively. These are ranks on the explicit unit subspaces, not a claim about the class group. An element in the kernel of \(\ell|_U\) satisfies all local Selmer conditions, so the equal ranks imply \(\ell|_U\) is injective. Consequently
\[
  \ell(U)\subseteq\ell(G)\subseteq\ell(U)^\perp=\ell(U).
\]
Thus every possible tuple of local Kummer images is already seen in the computed unit subgroup, without a class-number hypothesis. The leaf computation in [2, Proposition 17.4 and Supplement Table S35] leaves the two disks \(j\in-216+3^7\mathbf Z_3\) and \(j\in-13824+3^6\mathbf Z_3\), and no leaf for the third comparator. In these two disks \(3\nmid c\) and \(1-j/1728=a^2/c^{13}\) has valuation 2: it differs from \(9/8\) or \(9\) by a term of valuation at least 4 or 3, respectively. Thus \(v_3(a)=1\), impossible for a square. This bypass establishes the square specialization, not the general exponent-13 classification in [2].

# The terminal signature \((3,5,11)\)

Use the signed equation \(X^5+Y^3=Z^{11}\), with \(Z\geq2\) by simultaneous negation if necessary. The Baker bound from the exact interval certificate gives
\[
  \max(|X|^5,|Y|^3,Z^{11})<10^{85}.
\]
We use the wider box \(-10^{17}<X<10^{17}\), \(2\leq Z\leq55\,000\,000\). The modular reduction in the detailed proof (§6.228 and its supporting notes), using the Frey curve and level-lowering inputs [6,7], leaves direct congruences to just two reference surfaces, at \(t=-X^5/Y^3=-1/8,9/8\). Both opposite real-multiplication orientations are excluded at 19. The two direct congruences impose the following singleton good-reduction residues at the stated primes; the oriented computation admits both nodal signs and checks that the nodal alternative is absent for each listed prime.

| Reference \(t\) | Rational primes | Necessary congruences |
|:---|:---|:---|
| \(-1/8\) | 19, 41, 59, 89, 151, 239, 379, 401 | \(9X^5=Z^{11}\), \(9Y^3=8Z^{11}\) |
| \(9/8\) | 19, 31, 61, 71, 101, 109, 139, 149, 199, 239, 281 | \(X^5=9Z^{11}\), \(Y^3=-8Z^{11}\) |

At every listed prime \(Z\) is a unit. The table follows by solving for \(X^5,Y^3\) from the singleton \(X^5/Y^3\) and their sum. For each \(Z\) in the box first require a fifth and a cube residue at each listed prime. For each remaining \(Z\), combine the complete fifth-root lists by CRT and lift every resulting residue to the entire signed \(X\) interval. For every lift test that \(Z^{11}-X^5\) is a cube residue modulo 9, 27 and every additional prime below 215 congruent to 1 modulo 3, and that \(\gcd(X,Z)=1\). These necessary conditions reject every pair:

| Reference \(t\) | Eligible \(Z\) | CRT classes summed over \(Z\) | Signed lifts | Survivors |
|:---|---:|---:|---:|---:|
| \(-1/8\) | 14,437 | 1,804,625 | 16,087,117 | 0 |
| \(9/8\) | 24 | 75,000 | 5 | 0 |

The independent Python enumeration and C++ enumeration agree, including counts before the final filters. The Python program derives the prime lists from all 60 oriented trace rows and uses a two-prime CRT on \(Z\) first. The C++ program scans consecutive \(Z\) and was rerun in reverse CRT and filter order. This is a joint exhaustive calculation, not a claim that either modular branch fails at an individual completion. Together with the preceding cases it proves the stated implication.

# An alternative using one numerical abc constant

**Theorem.** Suppose \(X\le1024\operatorname{rad}(UVX)^{5/4}\) for each positive pairwise coprime sum \(U+V=X\) in which all three terms are cubefull: every prime dividing a term has valuation at least three. Then Beal's conjecture holds.

The bound on all coprime sums is false. Browkin's published table ([p. 104, entry 3](https://doi.org/10.7169/facm/1229696557)) records \(19\cdot1307+7\cdot29^2\cdot31^8=2^8\cdot3^{22}\cdot5^4\), for which \(X^4>1024^4\operatorname{rad}(UVX)^5\). The first term is squarefree, so the example does not address the cubefull hypothesis. That restricted bound is not asserted to follow from ordinary abc or from Baker's inequality. This correction does not change the original Baker-to-Beal argument.

Sort the normalized exponents as \(a\le b\le c\) and put \(S=1/a+1/b+1/c\). The inequalities \(2^c\le X\) and \(\operatorname{rad}(UVX)\le X^S\) bound the two-cube branch by \(c\le67\) and the other branch by \(c\le41\). The signed classical exclusions in the [complete proof](proof/one-abc-constant.md) then leave only rows with \(d=4abc-5(ab+ac+bc)>0\). For each row \(X\le 2^{\lceil40abc/d\rceil}\). The two replays search both the sum and the absolute difference of the \(b\)-th and \(c\)-th powers against exact \(a\)-th powers, requiring coprimality. On 85 nonempty exponent rows, both exhaust exactly 12,552,511 base pairs with zero primitive hits. The C++ replay uses no modular filters.

This is a separate numerical hypothesis, not a consequence of ordinary abc with an unspecified constant, or a claimed consequence of Baker's inequality. See the [complete proof and classical references](proof/one-abc-constant.md) and [replay guide](REPRODUCIBILITY.md).

# Reproducibility and disclosure

Project direction and correspondence: **Akram Younso**. Corresponding-author email: [AkramYounso@protonmail.com](mailto:AkramYounso@protonmail.com).

The [replay guide](REPRODUCIBILITY.md) gives executable commands and the oriented transcript digest. The proof cites, rather than independently reconstructs, some finite arithmetic in the source preprints, particularly the \(S\)-unit and local-disc computations at 13. The full chain is not currently kernel-formalized or independently peer-reviewed. OpenAI's Dot was used for research assistance, writing, programming and computational checks. This version is a research preprint, not a claim that Beal follows from ordinary abc or that the conjecture has been proved unconditionally.

# References

1. S. Laishram and T. N. Shorey, *Baker's explicit abc-conjecture and applications*, [arXiv:1112.2461](https://arxiv.org/abs/1112.2461).
2. M. Jaswal, *New exponents for the generalized Fermat equation \(x^2+y^3=z^n\)*, [Zenodo 23088578](https://doi.org/10.5281/zenodo.23088578); [programs and data](https://doi.org/10.5281/zenodo.23088537).
3. P. Chocian, *The primitive generalized Fermat equation \(x^3+y^5=z^7\)*, [arXiv:2609.26996](https://arxiv.org/abs/2609.26996).
4. M. Jaswal, *The generalized Fermat equation \(X^5+Y^3=Z^7\)*, [Zenodo 22949748](https://doi.org/10.5281/zenodo.22949748).
5. N. Freitas, B. Naskręcki and M. Stoll, *The generalized Fermat equation with exponents \(2,3,n\)*, [arXiv:1703.05058](https://arxiv.org/abs/1703.05058).
6. A. Pacetti and L. Villagra Torcomian, *On the generalized Fermat equation of signature \((5,p,3)\)*, [arXiv:2512.17845v1](https://arxiv.org/abs/2512.17845v1), especially Theorem 7.8.
7. M. Jaswal, *Real multiplication and the generalized Fermat equation \(x^5+y^3=z^p\)*, [Zenodo 23149237](https://doi.org/10.5281/zenodo.23149237).
