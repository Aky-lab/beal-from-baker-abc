#!/usr/bin/env python3
"""Independent arithmetic replay of the (3,5,7) terminal comparison.

An optional public companion ZIP checks archived packet logs and the textual
131-filter repair. It does not run companion programs or reconstruct operators.
"""

import argparse
from collections import Counter
import hashlib
from itertools import permutations
import json
from pathlib import Path
import re
import zipfile


MODULUS = 29
EXPECTED = [[6, 1, 5, 1, 1, 5], [4, 2, 3, 1, 6, 3],
            [4, 2, 6, 1, 1, 1], [3, 2, 6, 2, 4, 3]]
PACKETS = [[0, 1], [0, 0, 1], [2, 5, 1], [4, 3, 1], [-2, 1], [-5, 1]]
ARCHIVE_SHA = "ecc39d2944092fc2efbfdd17ffe9861e6c1ca68247b06af80bd7bd4bda166c37"


def trim(poly):
    poly = list(poly)
    while poly and not poly[-1]:
        poly.pop()
    return poly


def remainder(a, b, q):
    a, b = trim(x % q for x in a), trim(x % q for x in b)
    inv = pow(b[-1], -1, q)
    while len(a) >= len(b):
        k, c = len(a) - len(b), a[-1] * inv % q
        for i, bi in enumerate(b):
            a[k+i] = (a[k+i] - c*bi) % q
        a = trim(a)
    return a


def poly_gcd(a, b, q):
    while b:
        a, b = b, remainder(a, b, q)
    return a


def poly_product(a, b, f, q):
    p = [0] * (len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            p[i+j] = (p[i+j]+u*v) % q
    return remainder(p, f, q)


def x_power(n, f, q):
    acc, base = [1], [0, 1]
    while n:
        if n % 2:
            acc = poly_product(acc, base, f, q)
        base = poly_product(base, base, f, q)
        n //= 2
    return acc


def integer_eval(poly, a, q):
    acc = 0
    for c in reversed(poly):
        acc = (acc*a+c) % q
    return acc


def one_linear_two_cubics(poly):
    # f | X^(29^3)-X implies separability and factor degrees 1 or 3.
    # Exactly one F29 root therefore forces degrees (1,3,3) in degree 7.
    return (sum(integer_eval(poly, a, 29) == 0 for a in range(29)) == 1
            and x_power(29**3, poly, 29) == [0, 1])


def mul(a, b, q, d):
    return ((a[0]*b[0]+d*a[1]*b[1]) % q, (a[0]*b[1]+a[1]*b[0]) % q)


def eval_pair(poly, a, q, d):
    acc = (0, 0)
    for c in reversed(poly):
        u, v = mul(acc, a, q, d)
        acc = ((u+c) % q, v)
    return acc


def curve_count(curve, quadratic):
    elements = [(a, b) for a in range(29) for b in range(29 if quadratic else 1)]
    squares = Counter(mul(a, a, 29, 2) for a in elements)
    return 2+sum(squares[eval_pair(curve, a, 29, 2)] for a in elements)


def determinant(rows):
    out = 0
    for perm in permutations(range(len(rows))):
        sign = (-1)**sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
        product = sign
        for i, j in enumerate(perm):
            product *= rows[i][j]
        out += product
    return out


def resultant(f, g):
    m, n = len(f)-1, len(g)-1
    return determinant([[0]*i+list(reversed(f))+[0]*(n-1-i) for i in range(n)]
                       + [[0]*i+list(reversed(g))+[0]*(m-1-i) for i in range(m)])


def replay_terminal():
    assert one_linear_two_cubics([-3945, 3955, -483, 0, 0, 0, 0, 1])
    etas = [eta for eta in range(2, 29)
            if one_linear_two_cubics([-eta, 0, 0, 0, 0, 21, -35, 15])]
    assert etas == [10, 14, 24, 28]
    assert pow(2, 14, 29) == 28 and pow(3, 3, 7) == 6
    rows, curve_polys = [], []
    for eta in etas:
        t = eta*pow(eta-1, -1, 29) % 29
        c = [t*t, 0, 0, 10*t, 0, -12, 5]
        assert len(poly_gcd(c, [i*a % 29 for i, a in enumerate(c)][1:], 29)) == 1
        n1, n2 = curve_count(c, False), curve_count(c, True)
        A = 30-n1
        B, rem = divmod(A*A-842+n2, 2)
        assert rem == 0
        coeff = (-A % 7, (B-58) % 7)
        rows.append((eta, t, n1, n2, *coeff))
        curve_polys.append([coeff[1], coeff[0], 1])
    assert rows == [(10, 14, 29, 955, 6, 6), (14, 10, 22, 916, 6, 4),
                    (24, 25, 37, 931, 0, 4), (28, 15, 25, 883, 2, 3)]
    assert [[resultant(f, g) % 7 for g in PACKETS] for f in curve_polys] == EXPECTED
    assert all(not (eval_pair(f, (a,b), 7, 3) == (0,0) and
                        eval_pair(g, (a,b), 7, 3) == (0,0))
               for f in curve_polys for g in PACKETS for a in range(7) for b in range(7))
    print(f"ordinary rows: {rows}; 24 nonzero resultants; no common root in F49")


def hash_file(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def replay_archive(path):
    assert hash_file(path) == ARCHIVE_SHA
    with zipfile.ZipFile(path) as z:
        manifest = next(n for n in z.namelist() if n.endswith("/inputs/REPLAY_FILE_MAP.json"))
        prefix = manifest.removesuffix("inputs/REPLAY_FILE_MAP.json")
        mapping = json.loads(z.read(manifest))["files"]

        def extract(suffix):
            item, = [x for x in mapping if x["path"].endswith(suffix)]
            assert item["source"]["kind"] == "object"
            data = z.read(prefix + item["source"]["path"])
            assert len(data) == item["bytes"]
            assert hashlib.sha256(data).hexdigest() == item["sha256"]
            return data.decode()

        source = extract("/p7_level33_mod7_intersection.c")
        a131, a139 = (list(map(int, re.findall(r"\d+", re.search(
            rf"\bA{q}\[\]\s*=\s*\{{([^}}]+)\}}", source, re.S).group(1))))
                      for q in (131, 139))
        assert (-132) % 7 == 1 and sum(a131) % 7 != 0
        assert a139 == [0, 6] + [0]*47 + [1]
        assert all(eval_pair(a139, (a,b), 7, 3) == (0,0)
                   for a in range(7) for b in range(7))
        old_degree = "33,7,7,34,35,42,38,37,39,43,44,47,48,48,48,49,49,49"
        old_route = "A101,A109,A131,A139,A139,A139"
        assert source.count(old_degree) == source.count(old_route) == 1
        repaired = source.replace(old_degree, "33,7,7,34,35,42,38,37,39,43,44,47,48,48,49,49,49,49")
        repaired = repaired.replace(old_route, "A101,A109,A139,A139,A139,A139")
        assert hashlib.sha256(repaired.encode()).hexdigest() == (
            "b90f6fb5aa1cff02348fa19c72965c8769e3701c9131620be9ac094693c728ca")
        log = extract("verification/sectors/logs/hilbert-hecke-ambient-coverage.log")
        q29 = set()
        counts = {}
        for level, dim, total in [("22",8,4),("23",38,14),("32",28,12),("33",98,24)]:
            section = log.split(f"===== BEGIN CONSERVATIVE FILTERED AMBIENT LEVEL {level} =====")[1]
            section = section.split(f"===== END CONSERVATIVE FILTERED AMBIENT LEVEL {level} =====")[0]
            records = []
            for degree, multiplicity, sig in re.findall(
                    r"^joint packet f=(\d+) m=(\d+) signature: (.*)$", section, re.M):
                polynomials = [tuple(map(int, re.findall(r"\d+", a)))
                               for a in re.findall(r"\[[^\]]*\]", sig)]
                assert len(polynomials) == 20
                records.append((int(degree)*int(multiplicity), polynomials))
            assert len(records) == total and sum(row[0] for row in records) == dim
            assert len({tuple(row[1]) for row in records}) == total
            counts[level] = []
            for local in (-1,0):
                surviving = [row[1] for row in records if integer_eval(row[1][19], local, 7) == 0]
                counts[level].append(len(surviving))
                q29.update(row[4] for row in surviving)
        assert counts == {"22":[1,2], "23":[2,10], "32":[2,3], "33":[5,11]}
        assert q29 == {(0,1), (0,0,1), (2,1), (2,5,1), (4,3,1)}
        print("archive data only: confirmed 131-filter repair and 36 selected packet occurrences")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--companion-zip")
    args = parser.parse_args()
    replay_terminal()
    if args.companion_zip:
        replay_archive(args.companion_zip)


if __name__ == "__main__":
    main()
