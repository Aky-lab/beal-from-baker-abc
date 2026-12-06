"""Reject the reducible semisimplification at every good fibre over F_11."""
from collections import Counter

P = 11


def profiles_at_11():
    roots = [r for r in range(P) if (r*r-r-1) % P == 0]
    assert roots == [4, 8]
    assert [pow(3*(r+2), (P-1)//2, P) for r in roots] == [10, 10]
    # F_11[w] with w^2=2, and exact square counts in both fields.
    assert pow(2, 5, P) == 10
    q = range(P)
    elems = [(a, b) for a in q for b in q]

    def mul(x, y):
        a, b = x
        c, d = y
        return ((a*c + 2*b*d) % P, (a*d + b*c) % P)

    squares1 = Counter(a*a % P for a in q)
    squares2 = Counter(mul(u, u) for u in elems)
    sextics = []
    for u in elems:
        u3 = mul(mul(u, u), u)
        sextics.append((u, u3, mul(u3, u3)))

    for X, Y in elems:
        if (pow(X, 5, P) + pow(Y, 3, P)) % P == 0:
            continue
        # Two rational infinities in both fields because the sextic is monic.
        n1 = n2 = 2
        for (a, b), (c, d), (e, f) in sextics:
            v = (e+10*X*c+12*Y*a+5*X*X) % P
            w = (f+10*X*d+12*Y*b) % P
            n2 += squares2[v, w]
            if b == 0:
                assert w == 0
                n1 += squares1[v]
        S = P+1-n1
        twice_A2 = S*S - (P*P+1-n2)
        assert twice_A2 % 2 == 0
        yield (X, Y), (S % P, (twice_A2//2) % P)


def run():
    profiles = Counter(profile for _, profile in profiles_at_11())
    good = sum(profiles.values())
    assert good == 110
    assert (P-2, 1) not in profiles
    assert [(v, count) for v, count in sorted(profiles.items()) if v[0] == P-2] == [
        ((9, 3), 10), ((9, 8), 2)
    ]
    print(f"PASS all {good} smooth primitive residues: no Weil profile (−2,1)")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without python -O; assertions are rejecting checks.')
    run()
