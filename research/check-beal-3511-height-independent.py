#!/usr/bin/env python3
"""Independent rational-interval check for the (3,5,11) Baker box."""
from fractions import Fraction as Q
from math import factorial, isqrt, prod

def raw(x, n=48):
    u = (x-1)/(x+1)
    assert 0 <= u <= Q(1,3)
    D=1<<180
    p=0
    z=u
    for j in range(n):
        term=2*z/(2*j+1)
        p+=(term.numerator*D)//term.denominator
        z*=u*u
    tail=2*z/((2*n+1)*(1-u*u))
    # Each included term loses strictly less than 1/D; tail is rounded up.
    e=(tail.numerator*D+tail.denominator-1)//tail.denominator
    return Q(p,D),Q(p+n+e,D)

L2=raw(Q(2))

def logs(x):
    x=Q(x)
    assert x>0
    if x<1:
        lo,hi=logs(1/x)
        return -hi,-lo
    n=x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**n:
        n -= 1
    lo,hi=raw(x/2**n)
    return lo+n*L2[0],hi+n*L2[1]

def lo(x): return logs(x)[0]
def hi(x): return logs(x)[1]
sig=Q(103,165)
P=[p for p in range(2,270) if all(p%d for d in range(2,isqrt(p)+1))]
assert len(P)>=54
T=[p for p in range(2,625) if all(p%d for d in range(2,isqrt(p)+1))]
assert 6**4*625**len(T) < 5**4*prod(T)*2**202
# From X < 2^(101/2) R^(29/20) and R <= X^sig.
z_up=Q(101,2)*L2[1]/(1-Q(29,20)*sig)
assert lo(prod(P[:54]))>sig*z_up
z0=85*lo(10)
for u,v in [(3,5),(3,11),(5,11)]:
    # Replace the true orientation loss by a smaller directed value.
    d=lo(Q(u+v,v))/u+lo(Q(u+v,u))/v
    w0=sig*z0-d
    # Baker test is increasing in z for every k <= 53 above the box edge.
    assert w0>0 and (1-sig)*w0>53*sig
    checks=[]
    for k in range(3,54):
        w=max(w0, lo(prod(P[:k])))
        z=(w+d)/sig
        margin=(1-sig)*z+d-hi(Q(6,5))-k*hi(w)+lo(factorial(k))
        assert margin>0, (u,v,k,float(margin))
        checks.append((margin,k))
    margin,k=min(checks)
    print(f"PASS orientation {u},{v}: worst k={k}, margin > {(margin*10**6)//1}/1000000")
