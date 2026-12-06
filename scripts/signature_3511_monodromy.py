"""Exact branch-cycle arithmetic for the degree-12 mod-11 line cover."""
from collections import Counter
from itertools import product

P = 11
I = (1, 0, 0, 1)
CUSP = (1, 1, 0, 1)


def mul(a, b):
    x, y, z, t = a
    e, f, g, h = b
    return ((x*e+y*g) % P, (x*f+y*h) % P,
            (z*e+t*g) % P, (z*f+t*h) % P)


def inv(a):
    return (a[3], -a[1] % P, -a[2] % P, a[0])


def tr(a):
    return (a[0]+a[3]) % P


def cycle_lengths(a):
    x, y, z, t = a
    perm = []
    for q in range(P+1):
        u, v = (x*q+y, z*q+t) if q < P else (x, z)
        perm.append(u*pow(v, -1, P) % P if v % P else P)
    assert set(perm) == set(range(P+1))
    remaining = set(perm)
    lengths = []
    while remaining:
        q = min(remaining)
        n = 0
        while q in remaining:
            remaining.remove(q)
            q = perm[q]
            n += 1
        lengths.append(n)
    return sorted(lengths)


def generated(a, b):
    seen = {I}
    todo = [I]
    while todo:
        v = todo.pop()
        for s in (a,b):
            vs = mul(v,s)
            if vs not in seen:
                seen.add(vs)
                todo.append(vs)
    return len(seen)


def main():
    G = {a for a in product(range(P), repeat=4)
         if (a[0]*a[3]-a[1]*a[2]) % P == 1}
    assert len(G) == 1320
    Z = {a for a in G if mul(a, CUSP) == mul(CUSP, a)}
    assert len(Z) == 22
    # A, B, C are positive loops about 0, infinity, 1 in an order
    # with product 1. The two RM components supply the two traces of A.
    B = lambda a: mul(inv(a), inv(CUSP))
    traces0 = {(q-1) % P for q in range(P) if (q*q-q-1) % P == 0}
    assert traces0 == {3,7}
    todo = {a for a in G if tr(a) in traces0 and tr(B(a)) == P-1}
    assert len(todo) == 22
    found = Counter()
    while todo:
        a = min(todo)
        b = B(a)
        assert mul(mul(a,b),CUSP) == I
        orbit = {mul(mul(s,a),inv(s)) for s in Z}
        assert len(orbit) == 11 and orbit <= todo
        todo -= orbit
        assert generated(a,b) == 1320
        cycles = [cycle_lengths(s) for s in (a,b,CUSP)]
        assert cycles == [[1,1,5,5],[3,3,3,3],[1,11]]
        twice_genus_minus_two = -2*(P+1) + sum(P+1-len(v) for v in cycles)
        assert twice_genus_minus_two == 2
        found[tr(a)] += 1
        print("PASS", a, b, CUSP, cycles, "genus 2")
    assert found == {3:1,7:1}


if __name__ == "__main__":
    main()
