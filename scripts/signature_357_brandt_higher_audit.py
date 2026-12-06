#!/usr/bin/env python3
"""Rebuild higher level quaternionic operators; compare exact residual packets.

Usage: python scripts/signature_357_brandt_higher_audit.py COMPANION.zip [23 32 33]
Requires NumPy, SciPy, SymPy, python-flint. Archive programs are read as data.
"""
from collections import Counter
import hashlib
import itertools as it
import json
import re
import sys
from zipfile import ZipFile

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

import signature_357_brandt22_audit as first
from signature_357_filter_audit import archive_arrays


DIMENSIONS = {"22": (46,8), "23": (226,38), "32": (406,28), "33": (2026,98)}
BRANCH_COUNTS = {"22": (1,2), "23": (2,10), "32": (2,3), "33": (5,11)}


class RamifiedFive:
    """O/(sqrt(5)^3) in c + d*t, t^2=5, modulo (25,5)."""
    m=25

    def __init__(self):
        self.items=list(it.product(range(25),range(5)))
        self.inv={}
        for c,d in self.items:
            n=(c*c-5*d*d)%25
            if n%5:
                a=pow(n,-1,25)
                self.inv[c,d]=(c*a%25,-d*a%5)
        assert all(self.mul(x,y)==first.E for x,y in self.inv.items())

    def reduce(self,x):
        return x[0]%25,x[1]%5

    def mul(self,x,y):
        a,b=x; c,d=y
        return (a*c+5*b*d)%25,(a*d+b*c)%5

    def add(self,x,y):
        return self.reduce(first.add(x,y))

    def neg(self,x):
        return self.reduce(first.scale(-1,x))


def conjugate_order(q):
    """Extend w↦1−w by (i,j,k)↦(−i,−k,−j)."""
    def bar(c):
        a,b=c
        return a+b,-b

    a,b,c,d=q
    return bar(a),first.scale(-1,bar(b)),first.scale(-1,bar(d)),first.scale(-1,bar(c))


def check_terminal_primes(gens, chosen):
    # The companion's choice is conjugate to the manuscript's named one.
    basis=first.BASIS
    assert all(first.is_integral(conjugate_order(b)) and conjugate_order(conjugate_order(b))==b
               for b in basis)
    assert all(conjugate_order(first.qprod(a,b))==first.qprod(conjugate_order(a),conjugate_order(b))
               for a,b in it.product(basis,repeat=2))
    other=first.verify_ideals(29,[conjugate_order(q) for q in gens[29]])
    assert chosen==24 and other==6 and (2*other-1)%29==11


def projective_action(ring, w, units, gens):
    points,idx=first.chart(ring)
    s=next(s for s in ring.items if ring.mul(s,s)==ring.neg(first.E))

    def all_perms(qs, transpose):
        return np.array([first.permutation(ring,points,idx,q,s,w,transpose)
                         for q in qs],dtype=np.int32)

    return len(points), all_perms(units,False), {
        l: all_perms(gens[l],True) for l in first.PRIMES}


def orbits_and_matrices(model3,model5):
    n3,a3,h3=model3
    n5,a5,h5=model5
    actions=(a3[:,:,None]*n5+a5[:,None,:]).reshape((60,n3*n5))
    ids=np.full(n3*n5,-1,dtype=np.int32)
    representatives=[]
    sizes=[]
    for i in range(n3*n5):
        if ids[i]!=-1:
            continue
        orb=np.unique(actions[:,i])
        assert np.all(ids[orb]==-1)
        ids[orb]=len(sizes)
        sizes.append(len(orb))
        representatives.append(i)
    assert np.all(ids>=0)
    representatives=np.array(representatives,dtype=np.int32)
    sizes=np.array(sizes,dtype=np.int64)
    D=len(sizes)
    mats={}
    for l in first.PRIMES:
        degree=len(h3[l])
        pp=(h3[l][:,:,None]*n5+h5[l][:,None,:]).reshape((degree,n3*n5))
        targets=ids[pp]
        del pp
        # Each lift in a unit orbit has the same full target multiset.
        targets.sort(axis=0)
        for a in range(0,n3*n5,4096):
            right=min(a+4096,n3*n5)
            assert np.array_equal(targets[:,a:right],targets[:,representatives[ids[a:right]]])
        rc=targets[:,representatives].T.astype(np.int64)
        A=np.bincount((rc+D*np.arange(D,dtype=np.int64)[:,None]).ravel(),
                      minlength=D*D).reshape((D,D))
        assert np.all(A.sum(axis=1)==degree)
        assert np.array_equal(sizes[:,None]*A,sizes[None,:]*A.T)
        mats[l]=A
    return sizes,mats


def null_columns(a):
    aa,n=a.nullspace()
    ar,ac=aa.nrows(),aa.ncols()
    data=aa.entries()
    out=nmod_mat(ar,n,[x for i in range(ar) for x in data[i*ac:i*ac+n]],7)
    assert a*out==nmod_mat(a.nrows(),n,7)
    return out


def apply_filter(a,w,coeff):
    e=coeff[-1]*w
    for c in reversed(coeff[:-1]):
        e=a*e+c*w
    return w*null_columns(e)


def fm(a):
    m,n=a.shape
    return nmod_mat(m,n,a.ravel().tolist(),7)


def array(a):
    return np.array([int(x) for x in a.entries()],dtype=np.int64).reshape(a.nrows(),a.ncols())


def restrict_all(ops,w):
    b=array(w)
    _,piv=first.echelon(b.T)
    d=b.shape[1]
    assert len(piv)==d
    inv=fm(b[piv]).inv()
    out=[]
    for a in ops:
        aw=a*w
        r=inv*fm(array(aw)[piv])
        assert w*r==aw
        out.append(array(r))
    return out


def read_log(path,level):
    with ZipFile(path) as z:
        fn=next(n for n in z.namelist() if n.endswith('/inputs/REPLAY_FILE_MAP.json'))
        prefix=fn.removesuffix('inputs/REPLAY_FILE_MAP.json')
        rows=json.loads(z.read(fn))['files']
        row,=[r for r in rows if r['path'].endswith(f'/level{level}_20ops.log')]
        raw=z.read(prefix+row['source']['path'])
        assert hashlib.sha256(raw).hexdigest()==row['sha256'] and len(raw)==row['bytes']
    text=raw.decode()
    dims=[int(x) for x in re.findall(r'full intersection=(\d+)',text)]
    # Counter rather than a set: separate blocks can have identical
    # per-prime polynomials while differing in relative conjugation.
    packets=Counter()
    for d,m,s in re.findall(r'joint packet f=(\d) m=(\d) signature: ([^\n]+)',text):
        packets[(int(d),int(m),tuple(tuple(a) for a in json.loads(
            '['+s.replace('] [','],[')+']')))]+=1
    return dims,packets


def packets_independent(ops):
    """Refine by eigenvalue projections; use one common quadratic orientation."""
    d=ops[0].shape[0]
    blocks=[np.eye(d,dtype=np.int64)]
    for a in ops:
        bb=[]
        for b in blocks:
            t=first.restriction(a,b)
            for f,m in first.factors(t):
                k=first.kernel(first.polyeval(t,f))
                assert k.shape[1]==(len(f)-1)*m
                bb.append(b@k%7)
        assert sum(b.shape[1] for b in bb)==d
        blocks=bb
    out=Counter()
    for b in blocks:
        act=[first.restriction(a,b) for a in ops]
        factors=[first.factors(a) for a in act]
        assert all(len(fs)==1 for fs in factors)
        f=max(len(fs[0][0])-1 for fs in factors)
        assert f in (1,2) and b.shape[1]%f==0
        # In degree two, insist that all operators belong to the same
        # two-dimensional field algebra, including when multiplicity >1.
        basis=[np.eye(b.shape[1],dtype=np.int64)]
        if f==2:
            basis.append(act[next(i for i,fs in enumerate(factors) if len(fs[0][0])==3)])
        generated=np.array([x.ravel() for x in basis],dtype=np.int64)
        for a,fs in zip(act,factors):
            assert not np.any(first.polyeval(a,fs[0][0]))
            assert len(first.echelon(np.vstack([generated,a.ravel()]))[1])==f
        sig=tuple(fs[0][0] if len(fs[0][0])-1==f else (fs[0][0][0]**2%7,2*fs[0][0][0]%7,1)
                  for fs in factors)
        out[(f,b.shape[1]//f,sig)]+=1
    return out


def check_level(path,level,polys,sizes,mats):
    d,expected=DIMENSIONS[level]
    assert len(sizes)==d
    print(f"level {level}: {d} orbits, mass distribution {dict(Counter(map(int,sizes)))}",flush=True)

    # Integer products have entries bounded by the product of row sums,
    # far below signed 64-bit capacity. Check without reducing modulo 7.
    sp=[csr_matrix(mats[l]) for l in first.PRIMES]
    for a,b in it.combinations(sp,2):
        assert (a@b-b@a).nnz==0
    print("190 exact integer commutativity checks",flush=True)

    ops=[fm(mats[l]) for l in first.PRIMES]
    masses=fm(sizes.reshape(1,d))
    expected_dims,expected_packets=read_log(path,level)
    # Construct diagonal with a row-major literal only once.
    w=fm(np.eye(d,dtype=np.int64))
    dims=[]
    states=None
    for l,a in zip(first.PRIMES[:-2],ops):
        key="AF7" if l in (13,17) else ("A139" if l in (139,149,151) else f"A{l}")
        if l==131:
            states=[apply_filter(a,w,polys[key]),apply_filter(a,w,polys["A139"])]
        elif states is None:
            w=apply_filter(a,w,polys[key])
        else:
            states=[apply_filter(a,u,polys[key]) for u in states]
        n=w.ncols() if states is None else states[0].ncols()
        dims.append(n)
        print(f"ell={l}: {n}" + ("" if states is None else f" / repaired {states[1].ncols()}"),flush=True)
    assert states is not None and dims==expected_dims
    cusp=[w*null_columns(masses*w) for w in states]
    assert cusp[1].ncols()==expected
    assert cusp[0].ncols()==dims[-1]-1
    stacked=np.concatenate([array(w) for w in cusp],axis=1)
    assert fm(stacked).rank()==expected
    original=packets_independent(restrict_all(ops,cusp[0]))
    assert original==expected_packets
    restricted=restrict_all(ops,cusp[1])
    packets=packets_independent(restricted)
    print(f"packet profiles gained by repair: {dict(packets-original)}",flush=True)
    assert not (original-packets)
    counts=[]
    terminal=set()
    for trace in (6,0):
        n=0
        for (_,_,sig),mult in packets.items():
            if sum(c*trace**i for i,c in enumerate(sig[-1]))%7==0:
                n+=mult
                terminal.add(sig[first.PRIMES.index(29)])
        counts.append(n)
    assert tuple(counts)==BRANCH_COUNTS[level]
    print(f"level {level}: cusp dimension {expected}; {sum(packets.values())} packets; "
          f"T2 counts {counts}; T29 profiles {sorted(terminal)}",flush=True)
    return terminal,sum(counts)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    path=sys.argv[1]
    levels=sys.argv[2:] or ["23","32","33"]
    assert all(l in DIMENSIONS for l in levels)
    polys=archive_arrays(path)
    units,gens=first.read_archive(path)
    first.unit_check(units)
    assert sum(map(len,gens.values()))==1801
    chosen={l:first.verify_ideals(l,gens[l]) for l in first.PRIMES}
    check_terminal_primes(gens,chosen[29])
    base3={}
    base5={}
    profiles=set()
    survivors=0
    for l in levels:
        a,b=map(int,l)
        if a not in base3:
            base3[a]=projective_action(first.Ring(3**a),first.W,units,gens)
        if b not in base5:
            ring=first.Ring(5) if b==2 else RamifiedFive()
            w=first.W if b==2 else (pow(2,-1,25),pow(2,-1,5))
            base5[b]=projective_action(ring,w,units,gens)
        sizes,mats=orbits_and_matrices(base3[a],base5[b])
        term,n=check_level(path,l,polys,sizes,mats)
        profiles|=term
        survivors+=n
    if set(levels)==set(DIMENSIONS) and len(levels)==4:
        assert survivors==36 and profiles=={(0,1),(0,0,1),(2,1),(2,5,1),(4,3,1)}
    print("retained packet occurrences:",survivors,"union of terminal profiles:",sorted(profiles))


if __name__=="__main__":
    main()
