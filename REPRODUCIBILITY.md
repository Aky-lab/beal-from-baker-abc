# Reproducibility

Run from the root of this repository, with Python 3.11 or newer, a C++17 compiler with __int128 support, PARI/GP, and Node.js. Do not use Python's assertion-disabling optimization option. The terminal calculation requires no Python packages.

## Baker cutoff and final signature

~~~sh
node research/check-beal-baker-two-cubes.mjs
node research/check-beal-baker-normalized-gate.mjs
node research/check-beal-baker-quintic-heights.mjs
python3 research/check-beal-3511-height-independent.py
c++ -O3 -std=c++17 research/check-beal-3511-ghost-residues.cpp -o /tmp/beal-3511-points
/tmp/beal-3511-points 721 > ghost-residues.txt
gp -fq research/check-beal-3511-ghost-residue-orient.gp > oriented.txt
python3 research/check-beal-3511-ghost-residue-cert.py < oriented.txt
python3 research/check-beal-3511-ghost-terminal.py < oriented.txt
c++ -O3 -std=c++17 research/check-beal-3511-ghost-terminal.cpp -o /tmp/beal-3511-terminal
/tmp/beal-3511-terminal
/tmp/beal-3511-terminal 55000000 reverse
~~~

There are 60 oriented prime rows. Expected SHA-256 for **oriented.txt**: 
~~~text
fc2184c9df4856aba0017816e5d8e3e1544c4229a030a677c50917e45c18e050
~~~
Expected terminal ledgers (eligible Z, CRT classes, signed lifts, survivors):
~~~text
-1/8: 14437, 1804625, 16087117, 0
 9/8:    24,   75000,        5, 0
~~~

The C++ and Python implementations independently enumerate the same finite box. The earlier exact-conductor modular reduction has its own instructions in [the exact-level note](research/signature-3511-cm-split-exclusion.md), the [even-output note](research/signature-3511-evenz-hecke.md) and the [twisted-level note](research/signature-3511-output-coprime30.md). Those replays also need the named third-party data archive and packages. Download the V4 ZIP from [Chocian’s pinned companion release](https://github.com/bbpcho/primitive-357/releases/tag/replay-companion-2026-09-23.1). Some references in the extended proof notes describe earlier exploratory alternatives not needed for the final search.

## Square specialization at 13

Download [Jaswal’s programs and data](https://doi.org/10.5281/zenodo.23088537), then run:
~~~sh
python3 scripts/audit-beal-3413-unit-image.py generalized-fermat-2-3-n-data.zip
~~~

This audits the published logs and final rational valuation, not a reconstruction of omitted compact S-unit dumps or every local-disc computation. The mathematical role of those inputs is specified in [§6.229](proof/detailed-proof.md#6229-cubic-reciprocity-bypasses-the-class-groups-for-the-square-specialization-at-13).

## One numerical abc constant

From the repository root:

~~~sh
node research/check-beal-one-abc-constant.mjs
c++ -O3 -std=c++17 research/check-beal-one-abc-constant-direct.cpp -o /tmp/beal-one-abc
/tmp/beal-one-abc
~~~

The direct replay prints `85 12552511 30 0` (nonempty rows, pairs, imprimitive hits, primitive hits). The other replay checks 58,222 exact roots after residue filtering. See [the full proof](proof/one-abc-constant.md).

## Build the paper

The editable manuscript is **paper.md**. **paper.tex** is a standalone TeX version. With a standard TeX Live installation, run pdflatex twice on paper.tex. 
