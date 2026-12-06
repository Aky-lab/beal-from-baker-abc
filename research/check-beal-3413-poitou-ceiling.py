#!/usr/bin/env python3
"""Upper ceilings for a short-support unconditional explicit-formula test.
Read records [row,p,f_K,f_L,f_M] as JSON lines from the GP prime table."""
import json, sys
from collections import Counter
from fractions import Fraction as Q
B = (4931, 4888, 5171)

def log_upper(x):
    k = x.bit_length() - 1
    t = Q(x - 2**k, x + 2**k)
    s = sum((2*t**(2*j+1)/ (2*j+1) for j in range(10)), Q(0))
    return k*Q(693148,10**6) + s + 2*t**21/(21*(1-t*t))

def upper(k, support, n, r):
    # Bound f by one, omit the two nonpositive archimedean integrals and
    # the pole penalty, and sum all powers of each admitted prime.
    s = sum((log_upper(x)/(x-1)*k[x] for x in k if x<=support), Q(0))
    return Q(311,100) + Q(r,n) + 4*s/n

def lower(exp, n):
    return sum(Q(a)*b for a,b in zip(exp, (Q(6931,10000),Q(10986,10000),Q(25649,10000))))/n

rows = {i:[Counter(),Counter(),Counter()] for i in range(1,4)}
coverage = {i:[] for i in rows}
for line in sys.stdin:
    i,p,*v = json.loads(line); coverage[i].append(p)
    for k, arr in zip(rows[i],v):
        k.update(p**f for f in arr)
primes = [p for p in range(2,5172) if all(p%d for d in range(2,int(p**0.5)+1))]
for i,(k,l,m) in rows.items():
    assert coverage[i]==primes, (i, len(coverage[i]))
    bound = B[i-1]
    direct = upper(l,bound,56,0)
    full = upper(k+l+m,bound,126,6)
    compare_l = lower((84,60,54),56)
    compare_p = lower((186,132,121 if i==1 else 123),126)
    print(i, [sum(v for q,v in a.items() if q<=bound) for a in (k,l,m)],
          [float(x) for x in (direct,compare_l,full,compare_p)])
    # Above B, power indices divisible by three need no certificates.
    # Per norm there are at most 56 prime ideals, and log(q)/(q^3-1)<2/q^2.
    automatic = Q(8,bound)
    one_new = 4*log_upper(bound)/(56*(bound-1))
    needed = (compare_l-direct-automatic)/one_new
    count = needed.numerator//needed.denominator+1
    assert count == (5336,5570,5312)[i-1]
    print("new ideal lower threshold", count)
    assert direct < compare_l and full < compare_p and needed>5000
