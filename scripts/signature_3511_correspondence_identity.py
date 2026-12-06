import sympy as S
z,u,x,a,Q=S.symbols("z u x a Q")
f=z**6+10*Q*z**3+10*Q**2*z+5*Q**2
aa=8*z*z
bb=-2*(a+1)
b0=(2*a-6)*z**3+(2*a+10)*Q
c1=2*(a-1)*z
c0=(2*a-2)*z**4+(6*a+10)*Q*z
F=aa*x*x+(b0+u*bb)*x+c0+u*c1
D=aa*(1+a)*z/2+(1-a)*(aa*x+b0+u*bb)/2
N=-u*S.diff(F,z)-S.diff(f,z)*S.diff(F,u)/2
def rem(v):
    return S.rem(S.rem(S.expand(v),u*u-f,u),a*a-5,a)
assert rem(S.prem(N*N-f.subs(z,x)*D*D,F,x))==0
norm=rem((aa*x*x+b0*x+c0)**2-f*(bb*x+c1)**2)
assert S.degree(norm,z)==7
assert S.expand(S.Poly(norm,z).LC() - (96-32*a)*x) == 0
assert S.rem(norm,z,z)==0
assert S.expand(S.expand(norm).coeff(z) - 80*Q**2*(a+3)*x*(2-x)) == 0
print("PASS P=0 exact target curve identity and degree-six projection after removing vertical factor z")
