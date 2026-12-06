#!/usr/bin/env python3
"""Independent CRT exhaustion for the last two Baker-conditional Beal packets.

Usage:
    python3 research/check-beal-3511-ghost-terminal.py < oriented.txt
The input is the full oriented replay from §6.228, not a cut-down candidate
list. No floating point, third-party packages, or analytic assumption.
"""
from ast import literal_eval
from itertools import product
from math import gcd, isqrt, prod
import sys

HEIGHT = 10**85
XCAP = 10**17
ZCAP = 55_000_000
assert XCAP**5 == HEIGHT < ZCAP**11

def isprime(q):
    return q >= 2 and all(q % d for d in range(2, isqrt(q)+1))

def power_data(q, xc, yc, d):
    fifth = {}
    for x in range(1, q):
        fifth.setdefault(pow(x, 5, q), []).append(x)
    cube = {pow(y, 3, q) for y in range(q)}
    ia, ib = xc * pow(d, -1, q), yc * pow(d, -1, q)
    return {
        z: fifth[xa]
        for z in range(1, q)
        if (xa := ia * pow(z, 11, q) % q) in fifth
        and ib * pow(z, 11, q) % q in cube
    }

def is_cube(a):
    a = abs(a)
    lo, hi = 0, 1 << ((a.bit_length()+2)//3)
    while lo < hi:
        m = (lo+hi)//2
        if m**3 < a:
            lo = m+1
        else:
            hi = m
    return lo**3 == a

def solve(primes, xc, yc, d, zmax):
    rows = [(q,power_data(q,xc,yc,d)) for q in primes]
    rows.sort(key=lambda x: (len(x[1])*10_000//x[0],x[0]))
    (p, P), (q, Q) = rows[:2]
    inv = pow(p,-1,q)
    zclasses = sorted(a + p*((b-a)*inv % q) for a,b in product(P,Q))
    zmod = p*q
    mod = prod(primes)
    weights = {p:(mod//p)*pow(mod//p,-1,p) for p in primes}
    rows = [(p,{z:[(weights[p]*x) % mod for x in xs] for z,xs in tab.items()}) for p,tab in rows]
    filters = []
    for q in [9,27] + [q for q in range(7,215) if q%3==1 and isprime(q) and q not in primes]:
        filt = tuple(pow(x,5,q) for x in range(q))
        cub = {pow(x,3,q) for x in range(q)}
        filters.append((q, filt, cub))
    zcount=crt=representatives=survivors=solutions=0
    for z0 in zclasses:
        for z in range(z0 if z0>=2 else z0+zmod, zmax+1, zmod):
            lists = [tab.get(z%q,()) for q,tab in rows]
            if not all(lists):
                continue
            zcount += 1
            targets = [(q, f, {(pow(z,11,q)-v)%q for v in cu}) for q,f,cu in filters]
            for a in map(sum, product(*lists)):
                crt += 1
                a %= mod
                # Python's // floors, so this is strictly above -XCAP.
                first = a + ((-XCAP-a)//mod+1)*mod
                for x in range(first,XCAP,mod):
                    representatives += 1
                    if -1 <= x <= 1:
                        continue
                    for q, f, good in targets:
                        if f[x%q] not in good:
                            break
                    else:
                        if gcd(x,z)>1:
                            continue
                        survivors += 1
                        diff = z**11-x**5
                        if 8 <= abs(diff) < HEIGHT and z**11 < HEIGHT and is_cube(diff):
                            solutions += 1
                            print("SOLUTION",x,z,diff)
    return zcount,crt,representatives,survivors,solutions

def main():
    data = [literal_eval(line) for line in sys.stdin]
    assert [r[0] for r in data] == [q for q in range(19,722) if q%5 in [1,4] and isprime(q)]
    zmax = int(sys.argv[1]) if len(sys.argv)>1 else ZCAP
    assert 2<=zmax<=ZCAP
    for i, (num, xc, yc, den, expected) in enumerate((
        (1,1,8,9,(14437,1804625,16087117,0,0)),
        (-9,9,-8,1,(24,75000,5,0,0)),
    )):
        primes = []
        for q, good, bad, _ in data:
            w = num*pow(8,-1,q)%q
            assert w in good[i]
            if good[i] == [w] and not bad[i]:
                primes.append(q)
        counts = solve(primes,xc,yc,den,zmax)
        print((str(-num)+"/8"), "P",prod(primes),"Z, CRT, signed reps, filtered, solutions:",counts,flush=True)
        if zmax==ZCAP:
            assert counts==expected

if __name__=="__main__":
    main()
