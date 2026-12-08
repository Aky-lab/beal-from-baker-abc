#!/usr/bin/env python3
"""Check all included cutoffs and omitted signatures, without root extraction."""
from math import lcm,isqrt
from itertools import combinations_with_replacement
from pathlib import Path
import sys
a,b,K=map(int,sys.argv[1:4])
rows={}
for line in Path(sys.argv[4]).read_text().splitlines():
    i,j,k,B,n,m=map(int,line.split())
    key=(i,j,k);assert key not in rows
    rows[key]=(B,n,m)
# Avoid decimal/log bounds: find the first integer k such that 2^k cannot be below the global cutoff.
num=b*105-a*71; den=b*105
assert num>0
Kden=K**den
maxexp=0
while 2**((maxexp+1)*num)<Kden: maxexp+=1
# The original generator's liberal global cap may give extra empty labels. Audit a superset if requested.
if len(sys.argv)>5:maxexp=max(maxexp,int(sys.argv[5]))
assert maxexp<10**9
labs=[n for n in range(3,maxexp+1) if n==4 or all(n%d for d in range(2,isqrt(n)+1))]
excluded={(3,4,4),(3,4,5),(3,4,7),(3,5,5),(4,4,5)}
nq=0
for i,j,k in combinations_with_replacement(labs,3):
    key=(i,j,k)
    if i==k or (i==j==3) or key in excluded:
        assert key not in rows
        continue
    L=lcm(i,j,k);D=b*L-a*(L//i+L//j+L//k)
    assert D>0
    lo=3**k if j==k else 2**k
    if key not in rows and (lo.bit_length()-1)*D>=K.bit_length()*b*L:
        continue
    den=(j+k)**(a*(L//j+L//k))
    rhs=K**(b*L)*k**(a*(L//j))*j**(a*(L//k))
    if key in rows:
        B,n,m=rows.pop(key);nq+=1
        assert B**D*den<=rhs<(B+1)**D*den
        assert n**j<=B<(n+1)**j and m**k<=B<(m+1)**k
        assert B>=lo and n>=2 and m>=2
    else:
        assert lo**D*den>rhs,(key,lo)
assert not rows
print("verified every included and omitted signature;",nq,"nonempty rows")

