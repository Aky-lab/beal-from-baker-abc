from ast import literal_eval
from math import isqrt, prod
import sys
rows=[literal_eval(line) for line in sys.stdin]
primes=[q for q in range(19,722) if q%5 in [1,4] and all(q%d for d in range(2,isqrt(q)+1))]
assert [r[0] for r in rows]==primes and len(rows)==60
expected=[
 [19,41,59,89,151,239,379,401],
 [19,31,61,71,101,109,139,149,199,239,281]]
for k,a in enumerate((1,-9)):
    keep=[]
    for q,g,b,u in rows:
        w=a*pow(8,-1,q)%q
        assert w in g[k]
        if len(g[k])==1 and not b[k]: keep.append(q)
    assert keep==expected[k]
    P=prod(keep)
    d=(9,17)[k]
    print(P,(P+d-1)//d)
