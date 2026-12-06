#!/usr/bin/env python3
"""Independent fifth-root and rational-reconstruction replay.

The Hensel/CRT enumeration and this finite sweep are not Lean certificates.
"""

from math import gcd, isqrt


def phi5(x, y):
    return x**4 - x**3*y + x*x*y*y - x*y**3 + y**4


def factor(n):
    d = 2
    while d*d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            yield d, e
        d += 1
    if n > 1:
        yield n, 1


def roots_at_prime_power(q, e):
    roots = [t for t in range(2, q) if pow(t, 5, q) == 1]
    assert len(roots) == 4
    m = q
    for _ in range(1, e):
        modulus = m*q
        roots = [
            t + m*(-((pow(t, 5, modulus)-1)//m)*pow(5*pow(t, 4, q), -1, q) % q)
            for t in roots
        ]
        m = modulus
        assert all(pow(t, 5, m) == 1 and t % q != 1 for t in roots)
    return m, roots


def reconstruct(t, M, B):
    """Find bounded positive x,y with gcd(x,y)=1 and x≡−t*y (mod M)."""
    A = -t % M
    old_r, r = A, M
    old_k, k = 0, 1
    old_y, y = 1, 0
    while r:
        q, rem = divmod(old_r, r)
        old_r, r = r, rem
        old_k, k = k, old_k + q*k
        old_y, y = y, old_y + q*y
        if y > B:
            break
        x = A*y - k*M
        if y and 0 < x <= B and gcd(x, y) == 1:
            return x, y
    return None


def crt_roots(factors, p):
    m, root_list = 1, [0]
    for q, e in factors:
        Q, rs = roots_at_prime_power(q, e*p)
        inv = pow(m, -1, Q)
        root_list = [r + m*((s-r)*inv % Q) for r in root_list for s in rs]
        m *= Q
    return m, root_list


def main():
    by_modulus = {}
    known = 0
    for x in range(1, 51):
        for y in range(x, 51):
            if gcd(x, y) != 1:
                continue
            M = phi5(x, y)
            if M <= 64 or M % 5 == 0:
                continue
            t = -x*pow(y, -1, M) % M
            B = isqrt(isqrt(2*M))
            assert pow(t, 5, M) == 1
            assert reconstruct(t, M, B) == (x, y)
            assert reconstruct(pow(t, 4, M), M, B) == (y, x)
            for k in (2, 3):
                candidate = reconstruct(pow(t, k, M), M, B)
                assert candidate is None or phi5(*candidate) != M
            orbit = frozenset(pow(t, k, M) for k in range(1, 5))
            assert len(orbit) == 4
            key = M, orbit
            assert key not in by_modulus
            by_modulus[key] = x, y
            known += 1
    bases, total = 0, 0
    for v in range(2, 2501):
        factors = tuple(factor(v))
        if not all(q % 10 == 1 for q, _ in factors):
            continue
        bases += 1
        for p in range(3, 17):
            M, roots = crt_roots(factors, p)
            assert M == v**p and len(set(roots)) == 4**len(factors)
            B = isqrt(isqrt(2*M))
            assert 2*B*B < M
            for t in roots:
                assert pow(t, 5, M) == 1
                assert reconstruct(t, M, B) is None
                total += 1
    print(f"Recovered {known} representations; checked both excluded orbit positions")
    print(f"Rejected {total} roots for {bases} split-supported v ≤ 2500 and 3 ≤ p ≤ 16")


if __name__ == "__main__":
    main()
