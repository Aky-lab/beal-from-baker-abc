#!/usr/bin/env python3
from itertools import combinations_with_replacement
from math import gcd,lcm,isqrt
from fractions import Fraction
import sys
a,b,K=map(int,sys.argv[1:4])
def ceil(x):return -((-x.numerator)//x.denominator)
def ir(n,e):
    if n<2:return n
    lo,hi=0,1<<((n.bit_length()+e-1)//e)
    while hi-lo>1:
        m=(hi+lo)//2
        if m**e<=n:lo=m
        else:hi=m
    return lo
def isprime(n):return n>1 and all(n%d for d in range(2,isqrt(n)+1))
assert K**25 < 10**88
d0=1-Fraction(71*a,105*b)
assert d0>0
globalB=10**ceil(Fraction(88,25)/d0)
maxexp=globalB.bit_length()-1
assert maxexp<10**9
labels=[x for x in range(3,maxexp+1) if x==4 or isprime(x)]
exc={(3,4,4),(3,4,5),(3,4,7),(3,5,5),(4,4,5)}
nrows=0; raw=0; sig=0
for i,j,k in combinations_with_replacement(labels,3):
    if i==k or i==j==3 or (i,j,k) in exc:continue
    D=1-Fraction(a,b)*(Fraction(1,i)+Fraction(1,j)+Fraction(1,k)); assert D>=d0
    sig+=1
    rough=min(globalB,10**ceil(Fraction(88,25)/D))
    if 2**k>rough:continue
    L=lcm(i,j,k); d=b*L-a*(L//i+L//j+L//k)
    den=(j+k)**(a*(L//j+L//k))
    rhs=K**(b*L)*k**(a*(L//j))*j**(a*(L//k))//den
    B=ir(rhs,d); assert B<2**254
    n,m=ir(B,j),ir(B,k)
    assert n<2**60 and m<2**60
    if n<2 or m<2 or j==k and n<3:continue
    nrows+=1;raw+=(n-1)*(m-1) if j!=k else (n-1)*(n-2)//2
    print(i,j,k,B,n,m)
print('exponent_max',maxexp,'signatures',sig,'nonempty',nrows,'raw_pairs',raw,file=sys.stderr)

