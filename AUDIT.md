# Audit status · 6 December 2026

The result is a computer-assisted preprint conditional on Baker’s explicit abc conjecture. This file distinguishes reproducibility checks from claims that cited articles were independently re-proved.

| Layer | Result |
|---|---|
| Baker normalization and terminal height | Exact reciprocal gate and all three orientation-sensitive height checks reran from a fresh public checkout. An independent directed-rational Python implementation verifies the same (10^{85}) terminal height cutoff. |
| Exact modular level and packet reduction at 11 | Fresh replays of the even-output, twisted-output and exact-conductor packet calculations passed. Exact-conductor replay returns the seven known packets at the stated four levels, with both orientations, including the two direct terminal packets at level (3,3). |
| Remaining CM and orientations at 11 | The nonsplit-CM rank calculation, finite local descent, archimedean/class bound, and three-place logarithm check reran. The conjugate packet exclusions at 19 also reran. The separate Baker reducible-Frey check reran. |
| Terminal calculation at 11 | All 60 oriented prime rows regenerated. The two terminal implementations agree: 16,087,117 and 5 signed lifts, zero surviving either branch. Forward and reversed C++ traversals agree. |
| Square specialization at 13 | The FNS comparison is cited; the finite mod-13 arithmetic and the exact published Jaswal unit-rank and leaf outputs were checked. The local-image proof does not use a class-number bound or GRH. The original degree-56 compact unit dumps and full disc calculations were not independently rebuilt. |
| Cubic–quintic sieve at 13 | A fresh exact replay checked 11,626,850,484 wheel residues and found 1,335 candidates for the exact cube test, with zero primitive solutions. |
| Signed fourth powers | The difference orientation in (4,4,p) for odd prime p is covered by [Kihel–Levesque, Theorem 2.1(i) at m=0](https://doi.org/10.4153/CMB-2002-028-1), which attributes this case to Cao. The sum orientation uses the cited fourth-power-plus-square result. |
| Other literature inputs | The signed scope and hypotheses of the relevant preprint classifications are identified in the paper. Their complete proofs and computations are not independently rebuilt here. |

The full proof has not been Lean-formalized or independently peer-reviewed. The result is not stated for ordinary abc alone or unconditionally.

## Revision 1.1.0: independent one-constant route

Both implementations were rerun: 85 nonempty exponent rows and 12,552,511 base pairs, with zero primitive hits. The C++ replay uses no residue prefilter. The cited classical classifications remain external mathematical inputs; the full revision is not Lean-formalized or independently peer-reviewed. The rebuilt PDF contains the separate theorem and embeds its fonts.

The all-sums 1024 premise in v1.1.0 is false. The [correction](ERRATUM.md) states the necessary cubefull scope and gives the published example. Neither finite replay uses a bound on sums outside that scope, and the original Baker proof does not use this premise.
