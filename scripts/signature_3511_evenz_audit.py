"""Conditional all-size mod-11 exclusion of the irreducible, even-Z sector."""
import argparse
from collections import Counter
import hashlib
from itertools import combinations, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

import signature_357_brandt22_audit as common
import signature_357_brandt_higher_audit as brandt

P = 11
ORDERS = (2, 7, 13, 17, 19, 29, 31, 41, 59, 61, 71, 79)
INERT = frozenset(common.INERT)
LABELS = tuple(z for q in ORDERS for z in ((q,) if q in INERT else (q, -q)))
DIGEST = "ecc39d2944092fc2efbfdd17ffe9861e6c1ca68247b06af80bd7bd4bda166c37"
INITIAL = {"22": (10,3,0,0), "23": (40,8,4,4),
           "32": (44,51,8,8), "33": (136,106,48,48)}
TERMINAL = {"22": (2,3,0,0), "23": (16,4,0,0),
            "32": (4,8,0,0), "33": (28,16,0,0)}
ORBIT_COUNTS = {"22": 46, "23": 226, "32": 406, "33": 2026}
PAIR_COUNTS = {7:8, 13:9, 17:9, 19:36, 29:46, 31:61,
               41:62, 59:71, 61:75, 71:82, 79:88}
TRACES_AT_TWO = (0, 10, 5, 6)


def trace_pairs():
    with TemporaryDirectory(prefix="beal-3511-") as tmp:
        exe = Path(tmp) / "points"
        src = Path(__file__).with_name("signature_3511_trace_pairs.cpp")
        subprocess.run(["c++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
        text = subprocess.run([exe], input=" ".join(map(str, ORDERS[1:])) + "\n",
                              text=True, check=True, capture_output=True).stdout
    result = {}
    for line in text.splitlines():
        q, _, nonrational, *pairs = line.split()
        q = int(q)
        assert q not in result and int(nonrational) == 0
        result[q] = {tuple(map(int, s.split(","))) for s in pairs}
        assert len(result[q]) == len(pairs) == PAIR_COUNTS[q]
        assert all((b,a) in result[q] and 0 <= a < 11 and 0 <= b < 11
                   for a,b in result[q])
    assert set(result) == set(ORDERS[1:])
    return result


def fmat(a):
    m,n = a.shape
    return nmod_mat(m,n,a.reshape(-1).tolist(),P)


def null_basis(a):
    k,n = a.nullspace()
    ans = nmod_mat(a.ncols(),n,[k[i,j] for i in range(a.ncols()) for j in range(n)],P)
    assert a*ans == nmod_mat(a.nrows(),n,P)
    return ans


def intersect(w, t, a):
    return w * null_basis(t*w-a*w)


def simultaneous_filter(level, sizes, matrices, allowed):
    d = len(sizes)
    assert d == ORBIT_COUNTS[level]
    sparse = {q: csr_matrix(a) for q,a in matrices.items()}
    for q,r in combinations(LABELS,2):
        assert (sparse[q]@sparse[r]-sparse[r]@sparse[q]).nnz == 0, (q,r)
    del sparse

    t2 = fmat(matrices[2])
    identity = fmat(np.eye(d,dtype=np.int64))
    mass = fmat(sizes.reshape(1,d))
    candidates = []
    dims = []
    for t in TRACES_AT_TWO:
        equations = nmod_mat(d+1,d,list((t2-t*identity).entries())+list(mass.entries()),P)
        w = null_basis(equations)
        dims.append(w.ncols())
        if w.ncols():
            candidates.append((t,w))
    assert tuple(dims) == INITIAL[level]
    for q in ORDERS[1:]:
        new = []
        t = fmat(matrices[q])
        r = fmat(matrices[-q]) if q not in INERT else t
        a_to_b = {}
        for a,b in sorted(allowed[q]):
            a_to_b.setdefault(a,[]).append(b)
        for at_two,w in candidates:
            for a,bs in a_to_b.items():
                v = intersect(w,t,a)
                if not v.ncols():
                    continue
                for b in bs:
                    u = intersect(v,r,b)
                    if u.ncols():
                        new.append((at_two,u))
        candidates = new
    totals = Counter()
    for t,w in candidates:
        totals[t] += w.ncols()
    terminal = tuple(totals[t] for t in TRACES_AT_TWO)
    assert terminal == TERMINAL[level], (level, terminal)
    assert terminal[2:] == (0,0)
    print(f"PASS level {level}: {tuple(dims)} -> {terminal}; no ±5 eigenclasses", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--level", choices=tuple(ORBIT_COUNTS), action="append")
    args = p.parse_args()
    if not __debug__:
        p.error("Run without python -O; the assertions are rejecting checks.")
    with args.archive.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == DIGEST
    allowed = trace_pairs()
    units, generators = common.read_archive(args.archive)
    common.unit_check(units)
    basis = common.BASIS
    assert all(common.is_integral(brandt.conjugate_order(b)) and
               brandt.conjugate_order(brandt.conjugate_order(b)) == b for b in basis)
    assert all(brandt.conjugate_order(common.qprod(a,b)) ==
               common.qprod(brandt.conjugate_order(a),brandt.conjugate_order(b))
               for a,b in product(basis,repeat=2))
    both = {}
    for q in ORDERS:
        r = common.verify_ideals(q,generators[q])
        both[q] = generators[q]
        if q not in INERT:
            both[-q] = [brandt.conjugate_order(g) for g in generators[q]]
            assert (r+common.verify_ideals(q,both[-q])) % q == 1
    common.PRIMES = LABELS
    for level in args.level or ORBIT_COUNTS:
        a,b = map(int,level)
        l3 = brandt.projective_action(common.Ring(3**a),common.W,units,both)
        l5 = brandt.projective_action(common.Ring(5) if b==2 else brandt.RamifiedFive(),
              common.W if b==2 else (pow(2,-1,25),pow(2,-1,5)),units,both)
        sizes,matrices = brandt.orbits_and_matrices(l3,l5)
        del l3,l5
        simultaneous_filter(level,sizes,matrices,allowed)
        del matrices


if __name__ == "__main__":
    main()
