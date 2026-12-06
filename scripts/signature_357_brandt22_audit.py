#!/usr/bin/env python3
"""Check right-ideal certificates and rebuild 20 level-(2,2) Brandt matrices.

Usage: python scripts/signature_357_brandt22_audit.py COMPANION.zip
The archive supplies literal certificate data only, never executable code.
"""
import ast
from collections import Counter
import hashlib
import itertools as it
import json
import math
import sys
import zipfile

import numpy as np
import sympy as sp

from signature_357_filter_audit import archive_arrays

Z, E, W = (0, 0), (1, 0), (0, 1)
PRIMES = (11, 13, 17, 19, 29, 31, 41, 59, 61, 71, 79, 89, 101,
          109, 131, 139, 149, 151, 7, 2)
INERT = {2, 7, 13, 17}


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(n, x):
    return n*x[0], n*x[1]


def mul(x, y):
    a,b=x; c,d=y
    return a*c+b*d, a*d+b*c+b*d


def total(xs):
    return sum(x[0] for x in xs), sum(x[1] for x in xs)


def halves(x):
    assert all(a % 2 == 0 for a in x)
    return x[0]//2, x[1]//2


def qconj(q):
    return q[:1]+tuple(scale(-1,x) for x in q[1:])


# Quaternion coordinates are stored doubled. These are the four doubled
# basis vectors, with determinant 1/4 after the factor of 2 is removed.
BASIS = (((-2,0),Z,Z,Z), (Z,(-2,0),Z,Z),
         (E,(-1,0),(-1,0),E), ((1,-1),(0,-1),(-1,0),Z))


def lattice(q):
    a,b,c,d=q
    # Inverse of the basis matrix, applied to q/2.
    return (halves(total([scale(-1,a),mul((-1,1),c),mul(W,d)])),
            halves(total([scale(-1,b),mul(W,c),mul((-1,1),d)])),
            d, scale(-1,add(c,d)))


def qprod(x,y):
    a,b,c,d=x; e,f,g,h=y
    return tuple(halves(total(terms)) for terms in (
        [mul(a,e),scale(-1,mul(b,f)),scale(-1,mul(c,g)),scale(-1,mul(d,h))],
        [mul(a,f),mul(b,e),mul(c,h),scale(-1,mul(d,g))],
        [mul(a,g),scale(-1,mul(b,h)),mul(c,e),mul(d,f)],
        [mul(a,h),mul(b,g),scale(-1,mul(c,f)),mul(d,e)]))


def nrd(q):
    return halves(halves(total([mul(x,x) for x in q])))


def det(matrix):
    n=len(matrix)
    return total([scale((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)),
                        product(matrix[i][j] for i,j in enumerate(p)))
                  for p in it.permutations(range(n))])


def product(xs):
    out=E
    for x in xs:
        out=mul(out,x)
    return out


def unit_check(archived):
    # Each doubled coordinate u has both |u| and |u'| at most 2.
    # Thus |b| <= 4/sqrt(5) < 2, |a| <= 2+|b|*w < 4.
    pool = [(a,b) for a,b in it.product(range(-3,4),range(-1,2))
            if 2*a*a+2*a*b+3*b*b<=8]
    all_units={q for q in it.product(pool, repeat=4)
               if total([mul(x,x) for x in q])==(4,0) and is_integral(q)}
    assert len(all_units)==120
    assert len(archived)==60 and all_units == set(archived) | {qneg(u) for u in archived}
    assert all(qprod(x,y) in all_units for x in all_units for y in all_units)
    return all_units


def is_integral(q):
    try:
        lattice(q)
    except AssertionError:
        return False
    return True


def qneg(q):
    return tuple(scale(-1,x) for x in q)


def pair_row(row):
    return tuple(tuple(row[i:i+2]) for i in range(0,8,2))


def rational_row(row):
    assert len(row)==8 and all(d in (1,2) for _,d in row)
    return pair_row([n*(2//d) for n,d in row])


def read_archive(path):
    with zipfile.ZipFile(path) as z:
        suffix='/inputs/REPLAY_FILE_MAP.json'
        names=[n for n in z.namelist() if n.endswith(suffix)]
        assert len(names)==1
        prefix=names[0][:-len(suffix)]+'/'
        fmap=json.loads(z.read(names[0]))['files']
        cert={}
        for row in fmap:
            name=row['path'].rsplit('/',1)[-1]
            if name!='p7_level33_quaternion_certificate.py' and not (
                name.startswith('p7_level33_hecke') and name.endswith('_data.py')):
                continue
            data=z.read(prefix+row['source']['path'])
            assert len(data)==row['bytes'] and hashlib.sha256(data).hexdigest()==row['sha256']
            for node in ast.parse(data).body:
                if not isinstance(node,ast.Assign) or len(node.targets)!=1:
                    continue
                label=node.targets[0]
                if not isinstance(label,ast.Name):
                    continue
                if label.id in ('UNITS2','HECKE11') or (label.id.startswith('HECKE')
                                                        and label.id.endswith('_EXACT')):
                    value=ast.literal_eval(node.value)
                    assert label.id not in cert
                    cert[label.id]=value
        by_prime={11:cert.pop('HECKE11')}
        units=list(map(pair_row,cert.pop('UNITS2')))
        for label,value in cert.items():
            if not isinstance(value,dict):
                value={int(label[5:-6]):value}
            assert not set(value) & set(by_prime)
            by_prime.update(value)
        assert set(by_prime)==set(PRIMES)
        return units,{l:list(map(rational_row,rows)) for l,rows in by_prime.items()}


class Ring:
    # Quotient by w^2=w+1 over Z/m, or a scalar factor w=root.
    def __init__(self,m,root=None):
        self.m=m
        self.root=root
        self.items=list(it.product(range(m),range(m))) if root is None else [(a,0) for a in range(m)]
        self.inv={}
        for a,b in self.items:
            norm=(a*a+a*b-b*b)%m
            if math.gcd(norm,m)==1:
                self.inv[a,b]=self.reduce(((a+b)*pow(norm,-1,m),-b*pow(norm,-1,m)))

    def reduce(self,x):
        a,b=x
        if self.root is not None:
            return (a+b*self.root)%self.m,0
        return a%self.m,b%self.m

    def mul(self,x,y):
        return self.reduce(mul(x,y))

    def add(self,x,y):
        return self.reduce(add(x,y))

    def neg(self,x):
        return self.reduce(scale(-1,x))

    def rank(self,rows):
        rows=[list(row) for row in rows if any(x!=Z for x in row)]
        d=0
        if not rows:
            return ()
        for j in range(len(rows[0])):
            piv=next((i for i in range(d,len(rows)) if rows[i][j]!=Z),None)
            if piv is None:
                continue
            rows[d],rows[piv]=rows[piv],rows[d]
            z=self.inv[rows[d][j]]
            rows[d]=[self.mul(z,a) for a in rows[d]]
            for i,r in enumerate(rows):
                if i!=d and r[j]!=Z:
                    s=self.neg(r[j])
                    rows[i]=[self.add(a,self.mul(s,b)) for a,b in zip(r,rows[d])]
            d+=1
        return tuple(tuple(row) for row in rows[:d])

    def down(self,v):
        return tuple(map(self.reduce,v))


def norm_abs(x):
    a,b=x
    return abs(a*a+a*b-b*b)


def verify_ideals(ell, gens):
    inert=ell in INERT
    assert len(gens)==(ell**2 if inert else ell)+1
    roots=[None] if inert else [r for r in range(ell) if (r*r-r-1)%ell==0]
    assert len(roots)==(1 if inert else 2)
    fields=[Ring(ell,r) for r in roots]
    field,=(f for f in fields if all(f.reduce(nrd(g))==Z for g in gens))
    assert len(field.inv)==len(field.items)-1
    classes=set()
    for g in gens:
        lattice(g); lattice(qconj(g))
        assert norm_abs(nrd(g))==len(field.items)
        # The norm generates this prime: it lies in it and its absolute norm
        # equals its residue-field order. Hence pO is contained in gO.
        rows=[field.down(lattice(qprod(g,b))) for b in BASIS]
        space=field.rank(rows)
        assert len(space)==2 and space not in classes
        if not classes:
            # Right action on this 2-space embeds the 4-dimensional algebra
            # into End_F(I). This also checks splitting at the dyadic prime,
            # without dividing by 2 in the residue field.
            act=[sum((field.down(lattice(qprod(a,b))) for a in [qprod(g,basis) for basis in BASIS]), ())
                 for b in BASIS]
            assert len(field.rank(act))==4
        classes.add(space)
    return field.root


def chart(ring):
    pts=[(E,x) for x in ring.items] + [(x,E) for x in ring.items if x not in ring.inv]
    return pts,{p:i for i,p in enumerate(pts)}


def qmatrix(q,r,s,w,transpose):
    # i=[[0,-1],[1,0]], j=diag(s,-s), k=i*j, s^2=-1.
    a,b,c,d=(r.mul(r.inv[r.reduce((2,0))],r.add(r.reduce((x,0)),r.mul(r.reduce((y,0)),w)))
             for x,y in q)
    nc=r.mul(s,c)
    sd=r.mul(s,d)
    lo,hi=r.add(b,sd),r.add(r.neg(b),sd)
    if transpose:
        lo,hi=hi,lo
    return r.add(a,nc),hi,lo,r.add(a,r.neg(nc))


def permutation(r, points, idx, q,s,w,transpose):
    a,b,c,d=qmatrix(q,r,s,w,transpose)
    out=[]
    for x,y in points:
        xx=r.add(r.mul(a,x),r.mul(b,y))
        yy=r.add(r.mul(c,x),r.mul(d,y))
        p=(E,r.mul(r.inv[xx],yy)) if xx in r.inv else (r.mul(r.inv[yy],xx),E)
        out.append(idx[p])
    assert len(set(out))==len(points)
    return out


def local_model(units,by_prime):
    r3,r5=Ring(9),Ring(5)
    p3,i3=chart(r3); p5,i5=chart(r5)
    assert (len(p3),len(p5))==(90,30)
    # Same coefficient basis (1,w) in both rings. w^2=w+1 modulo 5
    # is the dual number ring via w=(1+sqrt(5))/2.
    s3=next(s for s in r3.items if r3.mul(s,s)==r3.neg(E))
    s5=next(s for s in r5.items if r5.mul(s,s)==r5.neg(E))

    def combined(q,transpose):
        t=permutation(r3,p3,i3,q,s3,W,transpose)
        u=permutation(r5,p5,i5,q,s5,W,transpose)
        return [30*x+y for x in t for y in u]

    actions=[combined(q,False) for q in units]
    ids=[-1]*2700
    orbits=[]
    for i in range(2700):
        if ids[i]>=0:
            continue
        points=sorted({a[i] for a in actions})
        for j in points:
            assert ids[j]==-1
            ids[j]=len(orbits)
        orbits.append(points)
    assert len(orbits)==46
    sizes=list(map(len,orbits))
    matrices={}
    for l in PRIMES:
        action=[combined(q,True) for q in by_prime[l]]
        mat=[]
        for o in orbits:
            row=Counter(ids[a[o[0]]] for a in action)
            # Check descent on every lift of each orbit, not only its rep.
            assert all(Counter(ids[a[j]] for a in action)==row for j in o)
            mat.append([row[k] for k in range(46)])
        assert all(sum(row)==len(action) for row in mat)
        assert all(sizes[i]*mat[i][j]==sizes[j]*mat[j][i]
                   for i,j in it.product(range(46),repeat=2))
        matrices[l]=mat
    return sizes,matrices


def echelon(a):
    a=np.array(a,dtype=np.int64,copy=True)%7
    pivots=[]
    for j in range(a.shape[1]):
        n=len(pivots)
        rows=np.flatnonzero(a[n:,j])
        if not rows.size:
            continue
        i=int(rows[0])+n
        a[[i,n]]=a[[n,i]]
        a[n]=a[n]*pow(int(a[n,j]),-1,7)%7
        c=a[:,j].copy()
        c[n]=0
        a=(a-c[:,None]*a[n])%7
        pivots.append(j)
    return a,pivots


def kernel(a):
    re,piv=echelon(a)
    n=a.shape[1]
    free=[j for j in range(n) if j not in piv]
    out=np.zeros((n,len(free)),dtype=np.int64)
    out[free]=np.eye(len(free),dtype=np.int64)
    out[piv]=-re[:len(piv),free]%7
    assert not np.any(a@out%7)
    return out


def polyeval(a, coeff):
    ident=np.eye(a.shape[0],dtype=np.int64)
    out=ident*0
    for c in reversed(coeff):
        out=(a@out+c*ident)%7
    return out


def restriction(a, basis):
    _,piv=echelon(basis.T)
    n=basis.shape[1]
    assert len(piv)==n
    y=a@basis%7
    reduced,p=echelon(np.concatenate((basis[piv],y[piv]),axis=1))
    assert p==list(range(n))
    out=reduced[:,n:]
    assert np.array_equal(basis@out%7,y)
    return out


def factors(a):
    import warnings
    from sympy.utilities.exceptions import SymPyDeprecationWarning
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',SymPyDeprecationWarning)
        _,fs=sp.Poly(sp.Matrix(a.tolist()).charpoly().as_expr(),modulus=7).factor_list()
    return [(tuple(int(c)%7 for c in reversed(f.all_coeffs())),m) for f,m in fs]


def packet_split(ops, w):
    blocks=[w]
    for a in ops:
        bb=[]
        for b in blocks:
            t=restriction(a,b)
            for f,m in factors(t):
                k=kernel(polyeval(t,f))
                # Compare ordinary and generalized eigenspace dimensions.
                assert k.shape[1]==(len(f)-1)*m
                bb.append(b@k%7)
        assert sum(b.shape[1] for b in bb)==w.shape[1]
        blocks=bb
    out=set()
    for b in blocks:
        signatures=[]
        for a in ops:
            (f,m),=factors(restriction(a,b))
            assert not np.any(polyeval(restriction(a,b),f))
            signatures.append(f)
        degree=max(len(f)-1 for f in signatures)
        assert degree in (1,2) and b.shape[1]%degree==0
        signature=tuple(f if len(f)-1==degree else (f[0]**2%7,2*f[0]%7,1)
                        for f in signatures)
        out.add((degree,b.shape[1]//degree,signature))
    assert len(out)==len(blocks)
    return out


def filter_and_compare(path,sizes,matrices):
    import re
    arrays=archive_arrays(path)  # verifies the pinned ZIP digest as well
    mats=[np.array(matrices[l],dtype=np.int64) for l in PRIMES]
    assert all(np.array_equal(a@b,b@a) for a,b in it.combinations(mats,2))
    print("190 exact integer commutativity checks passed")
    packets=[]
    cusps=[]
    for repaired in (False,True):
        w=np.eye(len(sizes),dtype=np.int64)
        dims=[]
        for l,a in zip(PRIMES[:-2],mats):
            key="AF7" if l in (13,17) else (
                "A139" if l in (139,149,151) or (l==131 and repaired) else f"A{l}")
            poly=arrays[key]
            if repaired:
                # Supplement the squarefree-filter calculation with the
                # full primary part: no extra generalized vectors should enter.
                e=polyeval(a,poly)
                primary=e
                # Successive squaring to exponent 64 > ambient dimension.
                for _ in range(6):
                    primary=primary@primary%7
                assert kernel(e).shape[1]==kernel(primary).shape[1]
            w=w@kernel(polyeval(a,poly)@w%7)%7
            dims.append(w.shape[1])
        masses=np.array([sizes],dtype=np.int64)
        assert w.shape[1]==9
        w=w@kernel(masses@w%7)%7
        assert w.shape[1]==8
        packets.append(packet_split(mats,w))
        cusps.append(w)
        print(f"{'repaired' if repaired else 'original'} filter dimensions: {dims}; cusp {w.shape[1]}")
    assert len(echelon(np.concatenate(cusps,axis=1))[1])==8
    with zipfile.ZipFile(path) as z:
        fn=next(n for n in z.namelist() if n.endswith('/inputs/REPLAY_FILE_MAP.json'))
        prefix=fn.removesuffix('inputs/REPLAY_FILE_MAP.json')
        rows=json.loads(z.read(fn))['files']
        row,=[r for r in rows if r['path'].endswith('/level22_20ops.log')]
        raw=z.read(prefix+row['source']['path'])
        assert hashlib.sha256(raw).hexdigest()==row['sha256'] and len(raw)==row['bytes']
    recorded=set()
    for d,m,s in re.findall(r'joint packet f=(\d) m=(\d) signature: ([^\n]+)',raw.decode()):
        recorded.add((int(d),int(m),tuple(tuple(a) for a in json.loads('['+s.replace('] [','],[')+']'))))
    assert len(recorded)==4 and packets[0]==packets[1]==recorded
    for t, expected in [(6,1),(0,2)]:
        retained=[sig[PRIMES.index(29)] for _,_,sig in packets[1]
                  if sum(c*t**i for i,c in enumerate(sig[-1]))%7==0]
        assert len(retained)==expected
        assert set(retained)==({(0,1)} if t==6 else {(0,0,1)})
    print("four recorded packet signatures match all 20 operators, before and after the 131 repair")


def main():
    units,gens=read_archive(sys.argv[1])
    assert all(lattice(qprod(a,b)) for a,b in it.product(BASIS,repeat=2))
    assert all(lattice(qconj(a)) for a in BASIS)
    assert all(lattice(a) for a in [((2,0),Z,Z,Z),(Z,(2,0),Z,Z),
                                    (Z,Z,(2,0),Z),(Z,Z,Z,(2,0))])
    assert det([[qprod(a,b)[0] for b in BASIS] for a in BASIS])==(-1,0)
    unit_check(units)
    selected={l:verify_ideals(l,gens[l]) for l in PRIMES}
    print(f"{sum(map(len,gens.values()))} distinct right ideals checked, {len(gens)} primes")
    print("chosen split-prime roots of w^2-w-1:", {l:r for l,r in selected.items() if r is not None})
    sizes,mats=local_model(units,gens)
    print("orbit sizes:", dict(sorted(Counter(sizes).items())))
    traces={l:sum(mat[i][i] for i in range(46)) for l,mat in mats.items()}
    print("full-module traces:", traces)
    assert traces[11]-12==-8
    filter_and_compare(sys.argv[1],sizes,mats)
    if len(sys.argv)>2:
        with open(sys.argv[2],'w') as f:
            json.dump({"orbit_sizes":sizes,"operators":mats},f)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run this audit with assertions enabled')
    main()
