"""Verify the index-11 matching quotient and certify the resolvent separates."""
from itertools import product

from signature_3511_fingerprint import act
from signature_3511_monodromy import inv, mul
from signature_3511_model_monodromy import R, same

if not __debug__:
    raise SystemExit("Run without python -O; the assertions are rejecting checks.")

P = 11
LINES = range(12)
MATCH = ((0,5),(1,3),(2,6),(4,7),(8,9),(10,11))


def det(m):
    a,b,c,d = m
    return (a*d-b*c) % P


def norm(m):
    e = pow(next(x for x in m if x), -1, P)
    return tuple(x*e % P for x in m)


def times(m,n):
    return norm(mul(m,n))


def span(gens):
    seen = {norm((1,0,0,1))}
    stack = list(seen)
    while stack:
        u = stack.pop()
        for g in gens:
            v = times(u,g)
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


def matching(g,m):
    return tuple(sorted(tuple(sorted((act(g,x),act(g,y)))) for x,y in m))


def orbit(gens,m):
    return {matching(g,m) for g in gens}


def profile(g, orb):
    rem = set(orb)
    sizes = []
    while rem:
        m = next(iter(rem))
        length = 0
        while m in rem:
            rem.remove(m)
            length += 1
            m = matching(g,m)
        sizes.append(length)
    return sorted(sizes)


PGL = {norm(m) for m in product(range(P),repeat=4) if det(m)}
PSL = {m for m in PGL if pow(det(m),5,P)==1}
assert len(PGL)==1320 and len(PSL)==660
g,h = (0,1,2,0),(0,1,6,4)
A5 = span([g,h])
def order(m):
    return len(span([m]))
assert [order(m) for m in [g,h,times(g,h)]] == [2,3,5]
assert len(A5)==60
assert A5 == {m for m in PGL if matching(m,MATCH)==MATCH}
other = matching((2,0,0,1),MATCH)
orbits = [orbit(PSL,m) for m in [MATCH,other]]
assert all(len(o)==11 for o in orbits) and not orbits[0]&orbits[1]

for a,b in [((0,3,7,3),(3,5,4,7)), ((0,7,3,7),(7,8,8,3))]:
    assert span([a,b])==PSL
    assert times(times(a,b),(1,1,0,1))==norm((1,0,0,1))
    for orb in orbits:
        assert [profile(m,orb) for m in [a,b,(1,1,0,1)]] == [
            [1,5,5], [1,1,3,3,3], [11]]

C = {norm((a,(2*b)%P,b,a)) for a,b in product(range(P),repeat=2) if a or b}
N = span(C | {(1,0,0,10)}) & PSL
assert len(C)==12 and len(N)==12
c3 = next(m for m in C if order(m)==3)
frob = (0,2,1,0)
assert norm(frob) in C & PSL and order(frob)==2
for orb in orbits:
    o = {frozenset(orbit(N,m)) for m in orb}
    assert sorted(map(len,o))==[2,3,6]
    fixed = {m for m in orb if matching(c3,m)==m}
    assert frozenset(fixed) in o and len(fixed)==2
    assert all(matching(frob,m) in fixed-{m} for m in fixed)

# Algebraic functions that are equal identically cannot take distinct
# values at the regular basepoint. Complex ball disjointness certifies this.
inverse_label = {value:key for key,value in same[0][2].items()}
assert set(inverse_label)==set(LINES)
def invariant(m):
    return sum(R[inverse_label[i]]*R[inverse_label[j]] for i,j in m)
v = [invariant(m) for orb in orbits for m in sorted(orb)]
assert all(not a.overlaps(b) for i,a in enumerate(v) for b in v[:i])
print("PASS both A5 orbits, both branch triples, CM divisor and 22 separating values")
