# Audit status · 6 December 2026

The result is a computer-assisted preprint conditional on Baker’s explicit abc conjecture. This file distinguishes reproducibility checks from claims that cited articles were independently re-proved.

| Layer | Result |
|---|---|
| Baker normalization and terminal height | Exact reciprocal gate and all three orientation-sensitive height checks reran from a fresh public checkout. An independent directed-rational Python implementation verifies the same (10^{85}) terminal height cutoff. |
| Exact modular level and packet reduction at 11 | Fresh replays of the even-output, twisted-output and exact-conductor packet calculations passed. Exact-conductor replay returns the seven known packets at the stated four levels, with both orientations, including the two direct terminal packets at level (3,3). |
| Remaining CM and orientations at 11 | The nonsplit-CM rank calculation, finite local descent, archimedean/class bound, and three-place logarithm check reran. The conjugate packet exclusions at 19 also reran. The separate Baker reducible-Frey check reran. |
| Terminal calculation at 11 | All 60 oriented prime rows regenerated. The two terminal implementations agree: 16,087,117 and 5 signed lifts, zero surviving either branch. Forward and reversed C++ traversals agree. |
| Square specialization at 13 | The FNS comparison is cited; the finite mod-13 arithmetic and the exact published Jaswal unit-rank and leaf outputs were checked. The local-image proof does not use a class-number bound or GRH. The original degree-56 compact unit dumps and full disc calculations were not independently rebuilt. |
| Other literature inputs | The signed scope and hypotheses of the relevant preprint classifications are identified in the paper. Their complete proofs and computations are not independently rebuilt here. |

The full proof has not been Lean-formalized or independently peer-reviewed. The result is not stated for ordinary abc alone or unconditionally.
