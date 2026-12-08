# A piecewise numerical abc bound implying Beal's conjecture

**Akram Younso · Revised 8 December 2026**

[Manuscript PDF](beal-numerical-revision.pdf) · [TeX source](main.tex) · [TeX-only ZIP](beal-numerical-revision-tex.zip) · [Replay ZIP](beal-numerical-revision-replay.zip)

The main theorem adds \(D R^{105/71}\), with \(D=(12^{36}/(7^{21}5^{15}))^{1/71}\), to the released pointwise bound:
\[
  c>\max\{3300R^{27/20},8750R^{4/3},D R^{105/71}\},\qquad R=\operatorname{rad}(abc),
\]
for primitive positive power sums. It adds no classification or finite-census inputs to the [previous immutable release](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/numerical-envelope-piecewise-v1.0.0).

**Corollary 1.** With the stated additional signed classifications and [Różański's finite census](https://hexagonmath.org/pdf/2612.00637v1), \(c\le 13418R^{3/2}\) on all positive coprime sums implies Beal. It is not a proof of the numerical premise. Independent exact replays cover the decisive \((3,5,17)\) box through \(2^{120}\), and \((3,5,19)\) through \(2^{114}\), in all orientations, with zero primitive nonunit hits. They do not replay the entire cited census.

Run the new checks in the replay archive:
- python3 check-endpoint.py
- python3 check-3423.py
- node check-signed-35k.cjs

The earlier two limbs use the exact replays from the previous immutable release. AI research assistance developed the new endpoint and the additional corollary; the manuscript details what was independently checked. CC BY-SA 4.0 for this manuscript and original supplements.
