"""Exact oriented local exclusion of both conjugate ghost congruences."""
from ast import literal_eval
from itertools import product
from pathlib import Path
from subprocess import run

P = 19
MOD = 11


def profiles():
    def mul(v, w):
        a, b = v
        c, d = w
        return (a*c+2*b*d) % P, (a*d+b*c) % P

    assert pow(2, (P-1)//2, P) == P-1
    points = [(a, b) for a in range(P) for b in range(P)]
    sq = {t: 0 for t in points}
    for t in points:
        sq[mul(t, t)] += 1
    pre = []
    for t in points:
        z3 = mul(mul(t, t), t)
        pre.append((t, z3, mul(z3, z3)))

    def count(X, Y):
        n1 = n2 = 2
        for (a, b), (c, d), (e, f) in pre:
            z = ((e+10*X*c+12*Y*a+5*X*X) % P, (f+10*X*d+12*Y*b) % P)
            n2 += sq[z]
            if b == 0:
                v = pow(z[0], (P-1)//2, P)
                n1 += 1 + (1 if v == 1 else -1 if v else 0)
        S = P+1-n1
        B = S*S-(P*P+1-n2)
        assert B % 2 == 0
        return S, B//2-2*P

    ans = {}
    for X in range(P):
        for Y in range(P):
            if (X**5+Y**3) % P:
                ans[X, Y] = count(X, Y)
    return ans


def main():
    assert 9**2 % P == 5
    points = profiles()
    rows = {
        (row[0], row[1]): row[2:]
        for line in run(
            ["gp", "-fq", str(Path(__file__).with_name("signature_3511_packet_traces.gp"))],
            check=True, capture_output=True, text=True
        ).stdout.splitlines()
        if (row := literal_eval(line))
    }
    expected = [((1, 2), (4, -1), (9, 6), 7), ((-3, 6), (-6, 4), (4, 1), 13)]
    for i, ((u, v), (S, B), pair, t) in enumerate(expected, start=2):
        assert points[u % P, v % P] == (S, B)
        R, ordinary, mixed = rows[P, i]
        assert (R, ordinary) == (9, S)
        # Tr(E*Frob) is mixed. The eigenvalue on the first RM differential
        # is (1-sqrt(5))/2; specialize sqrt(5) to 4 at the coefficient prime.
        assert 20*B == 5*S*S-(S-2*mixed)**2
        a = (5*S+4*(S-2*mixed))*pow(10, -1, MOD) % MOD
        assert (a, (S-a) % MOD) == pair and pair[0] != pair[1]
        survivors = {
            XY for XY, (A, C) in points.items()
            if (A-S) % MOD == (C-B) % MOD == 0
        }
        orbit = {(u*d**3 % P, v*d**5 % P) for d in range(1, P)}
        assert len(survivors) == 18 and survivors == orbit
        assert all(Y and (-X**5*pow(Y**3, -1, P)) % P == t for X, Y in survivors)
        print("PASS: oriented traces", pair, "force the single orbit t =", t,
              "and exclude the conjugate congruence")
    projective_check(rows)


def projective_check(rows):
    def conj_mat(t, d):
        return norm((0, -d, 1, t))

    def norm(A):
        return tuple(x*pow(next(v for v in A if v % MOD), -1, MOD) % MOD for x in A)

    def times(A, B):
        a, b, c, d = A
        e, f, g, h = B
        return norm((a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))

    def inverse(A):
        a, b, c, d = A
        return norm((d, -b, -c, a))

    def order(A):
        U = one
        for k in range(1, 1321):
            U = times(U, A)
            if U == one:
                return k
        raise AssertionError("not a projective matrix")

    def trace(q, i):
        _, S, E = rows[q, i]
        return (5*S+4*(S-2*E))*pow(10, -1, MOD) % MOD

    one = (1, 0, 0, 1)
    full = {
        norm(A) for A in product(range(MOD), repeat=4)
        if (A[0]*A[3]-A[1]*A[2]) % MOD
    }
    assert len(full) == 1320
    for i, u, v, t, s in [(2, 19, 131, 9, 5), (3, 41, 101, 2, 7)]:
        assert (trace(u, i), trace(v, i)) == (t, s)
        A, B = conj_mat(t, u), conj_mat(s, v)
        assert (order(A), order(B)) == (10, 12)
        # The underlying two matrices have separable characteristic
        # polynomials, so each is conjugate to the stated companion matrix.
        assert (t*t-4*u) % MOD and (s*s-4*v) % MOD
        conj = {times(times(G, B), inverse(G)) for G in full}
        for C in conj:
            seen, queue = {one}, [one]
            for E in queue:
                for f in (A, C):
                    k = times(E, f)
                    if k not in seen:
                        queue.append(k)
                        seen.add(k)
            assert seen == full
        print("PASS: projective Frobenius orders 10 and 12 force PGL2(F_11)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without python -O; assertions are rejecting checks.")
    main()
