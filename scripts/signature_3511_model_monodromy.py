"""Certify the two branch permutations by complex ball root continuation."""
from ast import literal_eval
from os import environ
from pathlib import Path
from flint import arb, acb, acb_poly, ctx
from sympy.combinatorics import Permutation, PermutationGroup

if not __debug__:
    raise SystemExit("Run without python -O; the assertions are rejecting checks.")

embedding = int(environ.get("BEAL_SQRT5_SIGN", "-1"))
assert embedding in (-1, 1)
ctx.prec = int(environ.get("BEAL_MONODROMY_PREC", "160"))
assert ctx.prec >= 160
rr=[literal_eval(x) for x in (Path(__file__).resolve().parents[1] / "research/data/signature-3511-line-model.txt").read_text().splitlines()]
alpha=embedding*arb(5).sqrt()
v=[acb((a+b*alpha)/c) for a,b,c in rr]
d=acb_poly([-v[28],1])
p0=v[29]*acb_poly(v[31:33]+[1])**5*acb_poly(v[33:35]+[1])
p1=v[30]*acb_poly(v[35:39]+[1])**3
pdelta=p1-p0-d
tol=arb((1,-ctx.prec+62))
maxdepth=24

def poly(z):
    return p0+z*pdelta+z*z*d
def roots(z):
    r=poly(z).roots(tol=tol,maxprec=2*ctx.prec)
    assert len(r)==12
    # The ball method isolates all roots; require pairwise disjoint enclosures.
    assert all(not r[i].overlaps(r[j]) for i in range(12) for j in range(i))
    return r

def shifts(f,c):
    """Evaluate f(c+x) in exact-enclosing complex balls."""
    w=[acb(0)]
    for u in reversed(f.coeffs()):
        nd=[c*w[0]+u]+[w[i-1]+c*w[i] for i in range(1,len(w))]+[w[-1]]
        w=nd
    return w[:-1]

def norm(coeff,r,start=0):
    return sum((abs(v)*r**j for j,v in enumerate(coeff) if j>=start),arb(0))

def certify(z,w,R0,R1):
    F=poly(z)
    G=pdelta+2*z*d
    delta=abs(w-z)
    centers=[u.mid() for u in R0]
    disk=[]
    match=[]
    for i,c in enumerate(centers):
        # Trial radius is only a heuristic. Every resulting inequality below
        # is checked with enclosing balls.
        minsep=min(float(abs(c-c2)) for j,c2 in enumerate(centers) if j!=i)
        rad=arb(minsep/4)
        CF=shifts(F,c)
        CG=shifts(G,c)
        CD=shifts(d,c)
        for _ in range(9):
            rem=abs(CF[0])+norm(CF,rad,2)
            mag=abs(CF[1])*rad
            if mag>2*rem:
                break
            rad/=2
        else:
            return None
        if not mag > rem+delta*norm(CG,rad)+delta**2*norm(CD,rad):
            return None
        if not abs(R0[i]-c)<rad:
            return None
        found=[j for j,u in enumerate(R1) if abs(u-c)<rad]
        if len(found)!=1:return None
        disk.append(rad)
        match+=found
    if any(not abs(centers[i]-centers[j])>disk[i]+disk[j]
           for i in range(12) for j in range(i)):
        return None
    assert len(set(match))==12
    return [R1[i] for i in match]

reports=[]
def step(z,w,R0,R1=None,depth=0):
    assert depth<maxdepth, (z,w)
    if R1 is None:R1=roots(w)
    match=certify(z,w,R0,R1)
    if match is not None:
        reports.append(depth)
        return match
    m=(z+w)/2
    RM=roots(m)
    return step(m,w,step(z,m,R0,RM,depth+1),R1,depth+1)

def p(x,y):return acb(arb(x)/4,arb(y)/4)
base=p(2,2)
R=roots(base)
perms=[]
for polygon in [
    [base,p(1,1),p(-1,1),p(-1,-1),p(1,-1),p(1,1),base],
    [base,p(3,1),p(3,-1),p(5,-1),p(5,1),p(3,1),base]]:
    Q=R
    reports.clear()
    for z,w in zip(polygon,polygon[1:]):
        Q=step(z,w,Q,R if w==base else None)
    perm=Permutation([next(i for i,u in enumerate(R) if u.overlaps(w)) for w in Q])
    print("permutation",perm.array_form,"cycle sizes",sorted(map(len,perm.cyclic_form)),
          "steps",len(reports),"depth",max(reports),flush=True)
    perms.append(perm)
G=PermutationGroup(perms)
print("product", (perms[0]*perms[1]).array_form,sorted(map(len,(perms[0]*perms[1]).cyclic_form)))
print("group order",G.order())
assert G.order()==660 and G.is_transitive()
assert sorted([len(c) for c in perms[0].cyclic_form]) == [5,5]
assert sorted([len(c) for c in perms[1].cyclic_form]) == [3,3,3,3]
assert sorted([len(c) for c in (perms[0]*perms[1]).cyclic_form]) == [11]

from itertools import product
from signature_3511_monodromy import CUSP, mul, inv, tr, I
from signature_3511_fingerprint import act


def simultaneous_maps(P, Q):
    """All degree-12 equivariant bijections between generated actions."""
    maps=[]
    for y0 in range(12):
        h={0:y0}
        todo=[0]
        valid=True
        while todo and valid:
            x=todo.pop()
            for σ,τ in zip(P,Q):
                u=σ[x];w=τ[h[x]]
                if u in h:
                    if h[u]!=w:
                        valid=False
                        break
                else:
                    h[u]=w
                    todo.append(u)
        if valid and len(h)==12 and len(set(h.values()))==12:
            maps.append(h)
    return maps

P=[p.array_form for p in perms]
assert len(simultaneous_maps(P,P))==1 # no nontrivial geometric automorphisms
same=[]
for a in product(range(11), repeat=4):
    if tr(a) not in [3,7] or mul(a,inv(a))!=I:continue
    b=mul(inv(a),inv(CUSP))
    if tr(b)!=10:continue
    Q=[[act(g,j) for j in range(12)] for g in [a,b]]
    conjugators=simultaneous_maps(P,Q)
    assert len(conjugators) <= 1
    if conjugators:
        same.append((a,b,conjugators[0]))
assert len(same)==11 and len({tr(a) for a,_,_ in same})==1
print("matched PSL2 root action",same[0],flush=True)
