# Beal’s conjecture follows from Baker’s explicit abc conjecture

**Akram Younso · Computer-assisted preprint · 7 December 2026 (revised)**

[Read the PDF](paper.pdf) · [Manuscript source](paper.md) · [Detailed proofs](proof/detailed-proof.md) · [Reproduce the results](REPRODUCIBILITY.md) · [Audit status](AUDIT.md)

**Pointwise revision, 10 December 2026:** [PDF, TeX, and exact replay](numerical-envelope/revision-53000-9-7/README.md). The independently verified term \(53000R^{9/7}\) joins the three existing terms in the sufficient pointwise hypothesis. The separate \(13418 R^{3/2}\) corollary has not changed. Neither numerical premise is proved.

**Numerical-envelope revision, 8 December 2026:** [PDF, TeX, and exact replay](numerical-envelope/revision-105-71/README.md). Beal follows from the pointwise hypothesis \(c\le\max(3300R^{27/20},8750R^{4/3},D R^{105/71})\), where \(R=\operatorname{rad}(abc)\) and \(D=(12^{36}/(7^{21}5^{15}))^{1/71}\). With Różański's finite census and the additional cited classifications, Corollary 1 separately shows that \(c\le 13418R^{3/2}\) suffices. Neither numerical premise is proved. [Previous immutable revision](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/numerical-envelope-piecewise-v1.0.0).

Assuming Baker’s **explicit** abc inequality for (C>2), the proof excludes every primitive Beal signature, using the stated generalized Fermat preprints and their cited computations. The last case, (3,5,11), is closed by an exhaustive CRT calculation of both remaining oriented modular branches, with zero survivors in independent C++ and Python implementations.

Version 1.1 records an independent numerical implication, with [a separate proof](proof/one-abc-constant.md) and two exact replays. The displayed \(1024R^{5/4}\) inequality there should not be read as a true universal bound on unrestricted primitive abc triples. For this older implication it is sufficient to impose the bound on three-power sums only. The original [v1.0.0 release](https://github.com/Aky-lab/beal-from-baker-abc/releases/tag/v1.0.0) is unchanged.

This is not a proof from ordinary abc alone or a proof of unconditional Beal. The preprint is not fully Lean-formalized or independently peer-reviewed. See the paper for the exact dependencies and disclosure.

## An invitation to AI research laboratories

I invite researchers working on AI-assisted mathematical discovery to examine how [the paper](paper.pdf) turns Baker’s explicit abc conjecture into a finite problem for Beal’s conjecture. The [replay guide](REPRODUCIBILITY.md) shows how to reproduce the last step: independent C++ and Python implementations check the two remaining modular cases for signature (3,5,11) and find no survivors. The [audit](AUDIT.md) distinguishes these checks from the cited number-theory results on which the proof relies.

I welcome frontier-model access, compute credits, and research funding to continue this independent programme. A concrete next project is to formalize the reduction to finitely many exponent signatures and the final CRT sieve in Lean, with the imported modular results stated explicitly as hypotheses. That would make the in-repository part of the proof independently checkable without overstating what has been formalized.

Akram Younso · [Project contact](mailto:AkramYounso@protonmail.com)

## License

The original manuscript and supplementary materials in this repository are licensed under [Creative Commons Attribution–ShareAlike 4.0 International (CC BY-SA 4.0)](LICENSE). Third-party works and datasets remain under their respective licenses; links to them do not relicense them.
