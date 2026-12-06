"""Compare oriented traces against independent F_q and F_q^2 point counts."""
from ast import literal_eval
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

from signature_3511_monodromy import CUSP, mul


EXPECTED = {19: (22, 24), 29: (34, 32), 41: (50, 44), 61: (68, 62),
            79: (62, 82), 109: (98, 114), 131: (114, 126)}


def act(g, x):
    a, b, c, d = g
    u, v = (a*x+b, c*x+d) if x < 11 else (a, c)
    return u * pow(v, -1, 11) % 11 if v % 11 else 11


def boundary_counts(primes):
    def companion(s):
        return (0, 10, 1, s)
    groups = defaultdict(list)
    for g in product(range(11), repeat=4):
        a, b, c, d = g
        groups[(a*d-b*c) % 11].append(g)

    def contribution(inertia, order, q):
        orbit_index = {}
        for x in range(12):
            if x in orbit_index:
                continue
            y = x
            while y not in orbit_index:
                orbit_index[y] = x
                y = act(inertia, y)
            assert y == x
        power = (1, 0, 0, 1)
        for _ in range(q % order):
            power = mul(power, inertia)
        counts = set()
        for g in groups[q % 11]:
            if mul(g, inertia) == mul(power, g):
                counts.add(sum(orbit_index[act(g, x)] == x
                               for x in set(orbit_index.values())))
        assert len(counts) == 1, (inertia, order, q, counts)
        return counts.pop()

    result = {}
    for q in primes:
        count0 = {contribution(companion(s), 5, q) for s in [3, 7]}
        count1 = contribution(CUSP, 11, q)
        count_inf = contribution(companion(10), 3, q)
        assert (count0, count1, count_inf) == ({2}, 2, 2*(q % 3 == 2))
        result[q] = 4 + count_inf
    return result


def main(raw, oriented):
    reference = {}
    for line in Path(raw).read_text().splitlines():
        q, t, n1, n2, split = map(int, line.split())
        assert split == 1 and pow(q, 5, 11) == 10
        S = q + 1 - n1
        n = S*S - (q*q + 1 - n2)
        assert n % 2 == 0 and (q, t) not in reference
        reference[q, t] = (S, n//2 - 2*q)

    result = defaultdict(lambda: [0, 0])
    seen = set()
    for q, Q, r, s, T in map(literal_eval, Path(oriented).read_text().splitlines()):
        assert r*r % q == 5 and isinstance(T, int)
        t = pow(-6 * pow(5, -1, q) % q, 3, q) * pow(Q, -1, q) % q
        assert (q, t) not in seen
        seen.add((q, t))
        assert reference[q, t] == (s, Fraction(5*s*s - (s-2*T)**2, 20))
        for k, a in enumerate([4, 7]):
            tr = (s*pow(2, -1, 11) + a*(s*pow(2, -1, 11)-T)*pow(5, -1, 11)) % 11
            disc = (tr*tr - 4*q) % 11
            assert disc != 0
            result[q][k] += 2 * (pow(disc, 5, 11) == 1)

    assert seen == set(reference) and len(seen) == 455
    assert seen == {(q, t) for q in EXPECTED for t in range(2, q)}
    boundary = boundary_counts(EXPECTED)
    final = {q: tuple(n + boundary[q] for n in result[q]) for q in EXPECTED}
    assert final == EXPECTED, final
    for q, counts in final.items():
        print(q, counts)
    print("PASS: 455 exact oriented fibres, branch-orbit and projective counts")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without python -O; the assertions are rejecting checks.")
    main(*sys.argv[1:])
