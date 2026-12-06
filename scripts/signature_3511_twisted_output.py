"""Reject odd-Z solutions divisible by 3 or 5 via quadratic twists."""
import argparse
import hashlib
from itertools import combinations, product
from pathlib import Path

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

import signature_3511_evenz_audit as core

P = 11
QS = (2, 7, 13, 17, 19, 29, 31, 41)
CASES = {
    # Level, twists at 3/5: orbit count, dimensions at untwisted T2=0,-1,
    # dimensions of their sum after each prime through 41.
    (1, 1, 1, 1): (2, (0, 0), (0, 0, 0, 0, 0, 0, 0)),
    (1, 2, 1, 0): (6, (2, 0), (2, 2, 1, 0, 0, 0, 0)),
    (1, 3, 1, 0): (26, (8, 0), (8, 8, 6, 4, 4, 4, 0)),
    (2, 1, 0, 1): (10, (0, 0), (0, 0, 0, 0, 0, 0, 0)),
    (3, 1, 0, 1): (82, (4, 2), (6, 6, 6, 0, 0, 0, 0)),
}


def sign(q, d3, d5):
    n = q*q if q in core.INERT else q
    assert n % 3 in (1, 2) and n % 5 in (1, 4)
    return (-1)**(d3*(n % 3 == 2)+d5*(n % 5 == 4))


def screen(case, sizes, matrices, allowed):
    d, predicted_init, predicted_steps = CASES[case]
    _, _, d3, d5 = case
    assert len(sizes) == d
    sparse = {q: csr_matrix(a) for q, a in matrices.items()}
    for q, r in combinations(matrices, 2):
        assert (sparse[q]@sparse[r]-sparse[r]@sparse[q]).nnz == 0
    T2 = core.fmat(matrices[2])
    I = core.fmat(np.eye(d, dtype=np.int64))
    spaces = []
    initial = []
    for t in (0, -1):
        M = nmod_mat(d+1, d, list((T2-t*sign(2,d3,d5)*I).entries())
                     + list(map(int, sizes)), P)
        W = core.null_basis(M)
        initial.append(W.ncols())
        if W.ncols():
            spaces.append(W)
    assert tuple(initial) == predicted_init
    steps = []
    for q in QS[1:]:
        T, U = core.fmat(matrices[q]), core.fmat(matrices.get(-q, matrices[q]))
        c = sign(q,d3,d5)
        grouped = {}
        for t,u in sorted(allowed[q]):
            grouped.setdefault(c*t%P, []).append(c*u%P)
        nxt = []
        for W in spaces:
            for t, us in grouped.items():
                V = core.intersect(W,t,T)
                if V.ncols():
                    for u in us:
                        Y = core.intersect(V,u,U)
                        if Y.ncols():
                            nxt.append(Y)
        spaces = nxt
        steps.append(sum(W.ncols() for W in spaces))
    assert not spaces and tuple(steps) == predicted_steps, (case, initial, steps)
    print("PASS", case, "initial", tuple(initial), "steps", tuple(steps), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    args = p.parse_args()
    if not __debug__:
        p.error("Run without python -O; assertions are rejecting checks.")
    with args.archive.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == core.DIGEST
    allowed = core.trace_pairs()
    common, brandt = core.common, core.brandt
    units, gen = common.read_archive(args.archive)
    common.unit_check(units)
    basis = common.BASIS
    assert all(common.is_integral(brandt.conjugate_order(b)) and
               brandt.conjugate_order(brandt.conjugate_order(b)) == b for b in basis)
    assert all(brandt.conjugate_order(common.qprod(a,b)) ==
               common.qprod(brandt.conjugate_order(a),brandt.conjugate_order(b))
               for a,b in product(basis,repeat=2))
    both = {}
    for q in QS:
        r = common.verify_ideals(q,gen[q])
        both[q] = gen[q]
        if q not in core.INERT:
            both[-q] = [brandt.conjugate_order(g) for g in gen[q]]
            assert (r+common.verify_ideals(q,both[-q])) % q == 1
    common.PRIMES = tuple(both)
    for case in CASES:
        a,b,_,_ = case
        R5 = (common.Ring(5,3),common.Ring(5),brandt.RamifiedFive())[b-1]
        w = common.W if b<3 else (pow(2,-1,25),pow(2,-1,5))
        l3 = brandt.projective_action(common.Ring(3**a),common.W,units,both)
        l5 = brandt.projective_action(R5,w,units,both)
        sizes, matrices = brandt.orbits_and_matrices(l3,l5)
        screen(case,sizes,matrices,allowed)


if __name__ == "__main__":
    main()
