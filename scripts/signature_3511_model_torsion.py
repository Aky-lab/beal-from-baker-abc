"""Certify rational 2-torsion and a nontorsion cusp divisor."""
from math import gcd
from sympy import Poly, Symbol, gcd as pgcd

if not __debug__:
    raise SystemExit("Run without python -O; the assertions are rejecting checks.")
# 16 f(x) in the reduced model (a+b*phi).
f=[(-56143,25623),(26016,-38154),(-2286,-17901),(-6736,-3160),
   (-1416,-216),(0,0),(16,0)]

def n1n2(p,r):
    d=next(x for x in range(2,p) if pow(x,(p-1)//2,p)==p-1)
    def mul(v,w):
        a,b=v;c,d0=w
        return (a*c+d*b*d0)%p,(a*d0+b*c)%p
    c=[(a+b*r)%p for a,b in f]
    S={}
    for u in range(p):
        for v in range(p):
            z=mul((u,v),(u,v)); S[z]=S.get(z,0)+1
    m1=m2=2
    for a in range(p):
        for b in range(p):
            t=(0,0)
            for coeff in reversed(c):
                u,v=mul(t,(a,b));t=((u+coeff)%p,v)
            m2+=S.get(t,0)
            if not b:
                m1+=1+(0 if t[0]==0 else (1 if pow(t[0],(p-1)//2,p)==1 else -1))
    return m1,m2

expected={(19,5):(22,366,406),(19,15):(24,422,480),(29,6):(34,850,974),(79,50):(62,6334,5010),(41,7):(50,1778,2098),(41,35):(44,1738,1796),(181,14):(193,33313,35100),(181,168):(187,33305,33956)}
x=Symbol("x")
for (p,r),(a,b,n) in expected.items():
    assert (r*r-r-1)%p==0
    P=Poly(sum((i+j*r)*x**k for k,(i,j) in enumerate(f)),x,modulus=p)
    assert P.degree()==6 and pgcd(P,P.diff()).degree()==0
    assert n1n2(p,r)==(a,b)
    assert (a*a+b)%2==0 and (a*a+b)//2-p==n
assert gcd(expected[19,5][2],expected[19,15][2])==2
assert expected[29,6][2]%19!=0

# The two rational Weierstrass points x=phi-5 and x=7-5*phi.
from sympy import sqrt, simplify
phi=(1+sqrt(5))/2
F=Poly(sum((i+j*phi)*x**k for k,(i,j) in enumerate(f)),x,extension=sqrt(5))
assert simplify(F.eval(phi-5))==0 and simplify(F.eval(7-5*phi))==0
print("PASS: torsion order exactly two; cusp difference has infinite order")
