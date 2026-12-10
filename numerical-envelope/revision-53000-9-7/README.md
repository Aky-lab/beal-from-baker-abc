# Beal pointwise numerical-envelope revision

[Paper (PDF)](beal-pointwise.pdf) · [LaTeX source ZIP](beal-pointwise-tex.zip) · [Replay ZIP](beal-pointwise-replay.zip) · [SHA-256 checksums](SHA256SUMS)

This version adds `53000 R^(9/7)` to the three-term numerical implication. It does not prove a universal abc inequality or Beal’s conjecture. The separate `13418 R^(3/2)` corollary, with additional inputs, is unchanged.

## Replay the new term

Run `node replay/check-pointwise.mjs` with Node.js 18 or later. No dependencies or network are needed. The replay generates and checks 53 retained orientations in 20 signature boxes, visits 170,539,140 full-box pairs before filters, and checks 43,698 exact roots with zero primitive hits. `output.json` records the release replay. The code checks the new finite window and numeric comparisons, not the cited classifications or earlier height windows.

The earlier dependencies and their files are pinned in the [immutable 27/20 release](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/numerical-envelope-27-20-v1.0.0), [immutable 4/3 release](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/numerical-envelope-4-3-v1.0.0), and [immutable v4 companion](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/numerical-envelope-105-71-v1.0.1). Różański v2 is cited for the pointwise comparison; the separate corollary retains its original v1 census citation. Neither Yao's computation nor Różański's census is used for the new term.

Original text and verifier: CC BY-SA 4.0. See the manuscript for the AI disclosure.

