# Correction to the numerical premise in v1.1.0 / Hexagon v2

The independent numerical result in this revision was stated with a hypothesis on **all** positive coprime sums. That hypothesis is false. Browkin's published table ([p. 104, entry 3](https://projecteuclid.org/journals/functiones-et-approximatio-commentarii-mathematici/volume-39/issue-1/A-weak-effective-abc-conjecture/10.7169/facm/1229696557.pdf#page=2)) records
\[
  19\cdot1307+7\cdot29^2\cdot31^8=2^8\cdot3^{22}\cdot5^4.
\]
Here \(X=5020969537440000\) and \(R=4688222070\), and exact integer comparison gives \(X^4>1024^4R^5\) (indeed \(X^4>2048^4R^5\)). This is not a Beal counterexample. The [exact replay](research/check-unrestricted-abc-counterexample.mjs) verifies primality of the displayed factors, coprimality, the sum, the radical, and the inequality using integer arithmetic.

**Corrected conditional theorem.** Suppose \(X\le1024\,\operatorname{rad}(UVX)^{5/4}\) for every positive pairwise coprime sum \(U+V=X\) in which \(U,V,X\) are all cubefull, meaning that every prime dividing a term has valuation at least three. Then Beal's conjecture holds.

Every primitive Beal counterexample would be a sum on that locus. The numerical proof begins with such a candidate and uses the inequality only there, so the signature reduction and both finite replays are unchanged. The displayed abc triple is outside the cubefull locus because \(19\cdot1307\) is squarefree. The restricted inequality remains a hypothesis; no claim is made that ordinary abc or Baker's explicit inequality implies it.

The original Baker-to-Beal theorem, its cited inputs and its finite calculation do not use the 1024 premise and are unchanged.

## Correction package

- [Corrected manuscript PDF](paper.pdf)
- [Corrected TeX-only submission archive](submission/beal-hexagon-v3-tex.zip)

The archive contains only `main.tex`, byte-for-byte identical to `paper.tex` in this branch. The independent JS and C++ numerical replays each still return 85 nonempty exponent rows, 12,552,511 pairs, and zero primitive hits.

SHA-256:

```text
dda5c2d7b10f375f6ce6d7563d7a5d42fd15bd6077489a08e5b30066f03ca68e  paper.pdf
cac20a6325f6bd44d5dedf37d8b8f6f8031b6f5a77b7e4c1246dcfaf6fc111c1  submission/beal-hexagon-v3-tex.zip
```
