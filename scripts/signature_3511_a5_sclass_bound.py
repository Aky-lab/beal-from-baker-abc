"""Unconditional 2-rank <= 1 for the degree-24 root field's S-class group."""
from flint import arb, ctx

if not __debug__:
    raise SystemExit("Run without python -O; assertions are rejecting checks.")

ctx.prec = 128
# Multiplicities of norms of S-primes in L, checked by the PARI/GP replay.
norms = {64:2, 9:6, 81:2, 25:2, 625:2, 11:8}
n, c = 96, arb(8)
rdlog = arb(2).log()+arb(3).log()/6+arb(5).log()/2+arb(11).log()*2/3
# F(x) = exp(-(x/c)^2)/cosh(x/2). The archimedean correction
# beyond log(2) is <= 7*zeta(3)/(2*c^2).
hiI = arb(7)*arb(3).zeta()/(2*c*c)
loc = arb(0)
for q, multiplicity in norms.items():
    x=arb(q).log()
    for m in (1,2):
        z=m*x
        loc+=multiplicity * x * (-z/2-(z/c)**2).exp()/(z/2).cosh()/12
lo = (arb.const_euler()+(4*arb.pi()).log()-hiI
      -2*c*arb.pi().sqrt()/n+loc)
assert lo > arb("3.299") and rdlog < arb("3.280") and lo > rdlog
print(f"PASS S-split degree-96 contradiction: log(rd) >= {lo} > {rdlog}")
