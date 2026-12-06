# Independent terminal arithmetic audit of the (3,5,7) preprint

This checks finite inputs to the exceptional-field argument in
[Chocian, arXiv:2609.26996v1, §6.2](https://arxiv.org/html/2609.26996v1#S6.SS2).
It does **not** establish the full signature or independently construct the
Hecke operators.

## Recomputed terminal data

The independent Python script enumerates all 27 ordinary parameters
modulo 29, using polynomial remainders and the finite-field factor-degree
criterion, and recovers precisely 10, 14, 24, 28. It verifies the same
[1,3,3] pattern and squarefreeness for the defining exceptional polynomial
modulo 29. It independently checks the four ordinary sextics are squarefree.
The defining polynomial is not squarefree modulo 2; its factorization
alone therefore does not certify the splitting type of the field there.

Lean recomputes the four curve point-count pairs over the explicit
prime and quadratic field arithmetic models, using a separately
kernel-checked packed tally of square roots. It then computes the four
residual trace quadratics and the full 4×6 resultant matrix. No entry
vanishes. Lean also checks no common root in the explicit F49 model,
and verifies the integer norm identity behind the resultant, which
explains the common-root obstruction over extensions. The reported
point counts include the two points at infinity of the cited sextic
model. The finite counts of the two supplied stable fibres at 2
are checked separately; deriving those stable models is not part of
this certificate.

## Packet-input boundary

The [public replay companion](https://github.com/bbpcho/primitive-357/releases/tag/replay-companion-2026-09-23.1)
documents a missing allowable trace in the original filter at 131.
The optional independent archive audit first verifies the ZIP checksum
and exact selected entries, then checks that the original polynomial
does not vanish at the missing trace 1. The replacement is exactly
X⁴⁹−X and evaluates to zero at all 49 residues in the explicit model.
The checked source transformation matches the documented repaired digest.
This verifies that the replacement does not impose a scalar restriction
on an F49-valued trace; it does not verify the other filters.

The script independently reads the recorded packet signatures, verifies
their dimension totals, selects the 36 compatible occurrences by the
two local trace values at 2, and reconstructs the five distinct
irreducible-branch annihilators at 29 from those logs. This checks the
transcription and selection **conditional on the archived operators and
packet decomposition**. It does not reconstruct those operators, prove
the local trace formulas, check Jacquet–Langlands reduction, or verify
the pure-field or other descent sectors. The two residual character
factors are supplied inputs to the terminal resultant check.

Run `lake build`,
`lake env lean checks/Signature357Prime29Audit.lean`, and
`python3 scripts/signature_357_prime29_replay.py`.
The replay accepts `--companion-zip PATH` for the optional data-only audit.
It never executes programs from the archive.
