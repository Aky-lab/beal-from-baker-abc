# A piecewise numerical abc bound implying Beal's conjecture

Akram Younso, 8 December 2026. This revision keeps the 27/20 certificate and adds the independently verified four-thirds limb with prefactor 8,750. The pointwise maximum of the two bounds is a sufficient hypothesis, not a proved abc inequality.

- Manuscript: main.tex and beal-numerical-envelope.pdf.
- Reproduce the original manifest: python3 gen.py 27 20 3300 > regenerated.tsv && cmp regenerated.tsv rows
- Audit the original boxes: python3 audit.py 27 20 3300 rows 136
- Reproduce the original scan: compile wide.cc with C++17 and GMP; see run-shards.sh and replay-results.txt.
- Reproduce the uniform-height cutoff: node check-uniform-height.js
- Reproduce the new intervals, including both (4,4,7) orientations: node check-8750.mjs rows
- Alternative wheels and separate Gaussian/factorized check: node check-8750-alternate.cjs rows

The rows manifest is byte-identical to the file in tag numerical-envelope-27-20-v1.0.0. Verification is computer-assisted and is not a Lean proof or independent human review.

Text and original verification materials: CC BY-SA 4.0.
