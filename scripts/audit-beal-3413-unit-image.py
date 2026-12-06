#!/usr/bin/env python3
"""Audit Jaswal's published output dependencies used in §6.229.

Usage: python3 scripts/audit-beal-3413-unit-image.py generalized-fermat-2-3-n-data.zip
This does not regenerate the S-units or recompute any of the local descent logs.
"""
import hashlib
from fractions import Fraction
from pathlib import Path
import re
import sys
import zipfile

ARCHIVE = Path(sys.argv[1])
DIGEST = "7c7c18e4cc8e05d0bff32d420defa9deda1f17548ef671ebd68c4530495c12c6"
with ARCHIVE.open("rb") as stream:
    assert hashlib.file_digest(stream, "sha256").hexdigest() == DIGEST

root = "generalized-fermat-2-3-n-data/exponent-13/"
with zipfile.ZipFile(ARCHIVE) as ar:
    def get(path):
        return ar.read(root + path).decode("utf-8", errors="replace")

    for name, n, dim, leaf_total, survivors, second in (
        ("864a1", 45, 2, 9, [(-216, 7)], "v_selmer217"),
        ("864b1", 47, 4, 13, [(27, 7), (756, 7), (1485, 7)], "v3d_sel_rel"),
        ("864c1", 47, 2, 13, [], "selv"),
    ):
        out = get(f"02-03-local-images-selmer/output-global/global6_{name}.out")
        assert f"S-units: {n} generators" in out
        assert f"independent modulo cubes (character rank {n})" in out
        assert re.search(rf"dim L\(S,3\) = {n};.*minus part 20", out)
        assert f"dim Sel^(1 - zeta_3)(J_psi/K) = {dim} " in out
        assert f"rank of the Selmer group's image at the places above 3: {dim}" in out
        assert f"GLOBAL6 DONE {name}" in out
        own = get(f"second-programs/selmer-{name}/{second}.out")
        assert re.search(rf"(?:minus part 20|minus part: 20)", own)
        if name == "864a1":
            assert f"rank of Sel restricted to the primes above 3: {dim} (dim Sel {dim})" in own
        if name == "864b1":
            assert f"dim Sel = {dim} " in own
            assert f"rank of the restriction of Sel to the places above 3: {dim}" in own
        if name == "864c1":
            assert f"dim Sel = {dim}" in own
            assert f"rank of Sel at the places above 3: {dim}" in own

        disc = get(f"05-finish-3adic/output-selmer-runs/fin0_{name}_sel.out")
        assert f"dimension of the image of the Selmer span at 3 (sum over primes): {dim}" in disc
        found = [tuple(map(int, t)) for t in re.findall(
            r"leaf (-?[0-9]+) \+ 3\^([0-9]+) Z_3: compatible Selmer elements", disc
        )]
        assert found == survivors
        assert f"{leaf_total-len(survivors)} of {leaf_total} leaves excluded" in disc
        assert disc.rstrip().endswith(("exit status 0 for scripts/fin0.gp",
                                      f"exit status 0 for scripts/fin0.gp ({name})"))
        print(f"{name}: published unit subgroup dimension/rank {dim}/{dim}; {len(found)} compatible leaves")

def v3(n):
    assert n != 0
    n = abs(n)
    v = 0
    while n % 3 == 0:
        n //= 3
        v += 1
    return v

def valuation(q):
    return v3(q.numerator) - v3(q.denominator)

assert len({r % 3**7 for r in (27, 756, 1485)}) == 3
assert {r % 3**6 for r in (27, 756, 1485, -13824)} == {27}
for center, precision in ((-216, 7), (-13824, 6)):
    value = 1 - Fraction(center, 1728)
    assert valuation(value) == 2 < precision - v3(1728)
print("Published output checks and exact final valuation passed.")
