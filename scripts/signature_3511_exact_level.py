"""Exact-conductor residual eigenpackets for (3,5,11), and their identifications."""
from ast import literal_eval
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import argparse
import hashlib
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

import signature_3511_evenz_audit as core

P = 11
QS = (2,7,13,17,19,29,31,41,59,61,71,79,89,101,109,131,139,149,151)
LABELS = tuple(k for q in QS for k in ((q,) if q in core.INERT else (q,-q)))
CASES = {"22": ["J0,27"], "23": ["J0,1","J0,3","J0,9"],
         "32": ["Jinf"], "33": ["Js,-1/8","Js,9/8"]}
ENDPOINTS = {"J0,27":(0,27), "J0,1":(0,1), "J0,3":(0,3), "J0,9":(0,9),
             "Jinf":(1,0), "Js,-1/8":(1,2), "Js,9/8":(-3,6)}
COMMON, BR = core.common, core.brandt
ROOT = Path(__file__).resolve().parents[1]


def chart5(b):
    return COMMON.Ring(5,3) if b==1 else COMMON.Ring(5) if b==2 else BR.RamifiedFive()


def omega5(b):
    return COMMON.W if b<3 else (pow(2,-1,25),pow(2,-1,5))


def local(r,w,units):
    pts,idx = COMMON.chart(r)
    return pts,idx,BR.projective_action(r,w,units,{q:[] for q in COMMON.PRIMES})[1]


def orbits(A,B):
    n3,n5=A.shape[1],B.shape[1]
    mat=(A[:,:,None]*n5+B[:,None,:]).reshape((60,n3*n5))
    v=np.full(n3*n5,-1,dtype=np.int32)
    reps,sizes=[],[]
    for i in range(n3*n5):
        if v[i]>=0:
            continue
        ks=np.unique(mat[:,i])
        assert np.all(v[ks]==-1)
        v[ks]=len(sizes)
        sizes.append(len(ks))
        reps.append(i)
    assert np.all(v>=0)
    return v,np.array(reps),np.array(sizes)


def matrix(r,w,g):
    s=next(s for s in r.items if r.mul(s,s)==r.neg(COMMON.E))
    return COMMON.qmatrix(g,r,s,w,True)


def image(r,h,pt):
    a,b,c,d=h
    x,y=pt
    return r.add(r.mul(a,x),r.mul(b,y)),r.add(r.mul(c,x),r.mul(d,y))


def normalize(r,idx,x,y):
    return idx[(COMMON.E,r.mul(r.inv[x],y))] if x in r.inv else idx[(r.mul(r.inv[y],x),COMMON.E)]


def lower_indices(pts,idx,r,convert):
    return np.array([normalize(r,idx,*map(convert,pt)) for pt in pts])


def move(q,gens,r,pts,w,lo,ilow,convert,divide,other,op,oi,ow):
    F=COMMON.Ring(3) if q==3 else COMMON.Ring(5,3)
    p0,i0=COMMON.chart(F)
    klass={}
    for g in gens:
        assert COMMON.nrd(g)==((3,0) if q==3 else (2,1))
        assert COMMON.is_integral(g) and COMMON.is_integral(COMMON.qconj(g))
        m=matrix(F,COMMON.W,g)
        key,=[i for i,v in enumerate(p0) if image(F,m,v)==(COMMON.Z,COMMON.Z)]
        assert key not in klass
        m0=matrix(other,ow,g)
        klass[key]=matrix(r,w,g),[normalize(other,oi,*image(other,m0,v)) for v in op]
    assert len(klass)==len(p0)==(10 if q==3 else 6)
    rs,os=[],[]
    for pt in pts:
        key=normalize(F,i0,*map(convert,pt))
        M,U=klass[key]
        rs.append(normalize(lo,ilow,*map(divide,image(r,M,pt))))
        os.append(U)
    return np.array(rs),np.array(os)


def degeneracies(level,sizes,matrices,units,both,neighbours):
    a,b=map(int,level)
    X,wX=COMMON.Ring(3**a),COMMON.W
    Y,wY=chart5(b),omega5(b)
    x,y=COMMON.Ring(3**(a-1)),chart5(b-1)
    wx,wy=COMMON.W,omega5(b-1)
    p3,i3,A=local(X,wX,units)
    p5,i5,B=local(Y,wY,units)
    _,j3,C=local(x,wx,units)
    _,j5,D=local(y,wy,units)
    ids,reps,count=orbits(A,B)
    assert np.array_equal(count,sizes)
    low3,low5=orbits(C,B),orbits(A,D)
    down5=y.reduce if b==2 else lambda z:y.reduce((z[0]-z[1],2*z[1]))
    rr3=lower_indices(p3,j3,x,x.reduce)
    rr5=lower_indices(p5,j5,y,down5)

    def div3(v):
        assert v[0]%3==v[1]%3==0
        return x.reduce((v[0]//3,v[1]//3))

    def div5(v):
        if b==2:
            c=(v[0]+3*v[1])%5
            assert c==0
            return y.reduce((3*v[1],0))
        c,d=v
        assert c%5==0
        return y.reduce((d-c//5,2*(c//5)))

    F5=COMMON.Ring(5,3)
    first5=F5.reduce if b==2 else lambda z:F5.reduce((z[0]-z[1],2*z[1]))
    ts3,os3=move(3,neighbours[0],X,p3,wX,x,j3,COMMON.Ring(3).reduce,div3,Y,p5,i5,wY)
    ts5,os5=move(5,neighbours[1],Y,p5,wY,y,j5,first5,div5,X,p3,i3,wX)
    maps3=[(rr3[:,None]*len(p5)+np.arange(len(p5))[None,:]).ravel(),
           (ts3[:,None]*len(p5)+os3).ravel()]
    maps5=[(np.arange(len(p3))[:,None]*len(j5)+rr5[None,:]).ravel(),
           (os5.T*len(j5)+ts5[None,:]).ravel()]
    out=[]
    old=COMMON.PRIMES
    COMMON.PRIMES=(2,7,19,-19)
    try:
        for L,R,wl,wr,lo,maps in [(x,Y,wx,wY,low3,maps3),(X,y,wX,wy,low5,maps5)]:
            ml=BR.projective_action(L,wl,units,both)
            mr=BR.projective_action(R,wr,units,both)
            lsize,lm=BR.orbits_and_matrices(ml,mr)
            assert np.array_equal(lsize,lo[2])
            for f in maps:
                d=lo[0][f]
                rr=d[reps]
                assert np.array_equal(d,rr[ids])
                B0=np.zeros((len(reps),len(lsize)),dtype=np.int64)
                B0[np.arange(len(reps)),rr]=1
                for q in COMMON.PRIMES:
                    assert np.array_equal(csr_matrix(matrices[q])@B0,B0@csr_matrix(lm[q]))
                out.append(B0.T*count[None,:])
    finally:
        COMMON.PRIMES=old
    return np.vstack(out)


def reduction_reference():
    with TemporaryDirectory(prefix="beal-torsion11-") as tmp:
        prog = Path(tmp)/"traces"
        subprocess.run(["c++","-std=c++17","-O3",str(Path(__file__).with_name("signature_3511_trace_pairs.cpp")),
                        "-o",str(prog)],check=True)
        out=subprocess.run([prog],input=" ".join(map(str,QS[1:]))+"\n",text=True,
                           check=True,capture_output=True).stdout
    ans={}
    for line in out.splitlines():
        q,_,fail,*p=line.split()
        q=int(q)
        assert int(fail)==0 and q not in ans
        a={tuple(map(int,k.split(","))) for k in p}
        assert len(a)==len(p) and all((u,t) in a for t,u in a)
        ans[q]=a
    assert set(ans)==set(QS[1:])
    return ans


def point_counts(p,X,Y):
    d=next(a for a in range(2,p) if pow(a,(p-1)//2,p)==p-1)
    def mul(v,w):
        a,b=v
        c,e=w
        return (a*c+d*b*e)%p,(a*e+b*c)%p
    pts=list(product(range(p),repeat=2))
    sq=defaultdict(int)
    for t in pts:
        sq[mul(t,t)]+=1
    m1=m2=2
    for a,b in pts:
        z3=mul(mul((a,b),(a,b)),(a,b))
        z6=mul(z3,z3)
        key=((z6[0]+10*X*z3[0]+12*Y*a+5*X*X)%p,
             (z6[1]+10*X*z3[1]+12*Y*b)%p)
        m2+=sq[key]
        if b==0:
            k=pow(key[0],(p-1)//2,p)
            m1+=1+(1 if k==1 else -1 if k else 0)
    return m1,m2


def cm_orientation(p,Y,r,S):
    if p%5==4:
        assert S==0
        return 0
    z=next(z for z in range(2,p) if pow(z,5,p)==1 and
           (z+pow(z,-1,p))%p==(r-1)*pow(2,-1,p)%p)
    c=[next(c for c in range(1,p) if pow(c,(p-1)//5,p)==pow(z,j,p)) for j in (2,-2)]

    def tr(c0):
        return -1-sum(1 if (u:=pow((x**6+12*c0*x)%p,(p-1)//2,p))==1 else -1 if u else 0
                      for x in range(p))
    assert S==tr(Y)
    return -sum(tr(Y*pow(a,-1,p)%p) for a in c)


def known(roots):
    out=subprocess.run(["gp","-fq",str(Path(__file__).with_name("signature_3511_packet_traces.gp"))],
                       text=True,check=True,capture_output=True).stdout
    table={(q,i):(r,S,T) for q,i,r,S,T in map(literal_eval,out.splitlines())}
    labels=["Jinf","Js,-1/8","Js,9/8"]
    ans={}
    for name,(X,Y) in ENDPOINTS.items():
        pairs=[]
        for q in QS[1:]:
            n1,n2=point_counts(q,X,Y)
            S=q+1-n1
            if q in core.INERT:
                assert S==0 and (q*q+1-n2)%2==0
                a=(q*q+1-n2)//2%P
                pairs.append((a,a))
                continue
            if X==0:
                a,T=roots[q],cm_orientation(q,Y,roots[q],S)
            else:
                a,U,T=table[q,1+labels.index(name)]
                assert S==U
            B=Fraction(5*S*S-(S-2*T)**2,20)
            assert 2*(B+2*q)==S*S-(q*q+1-n2)
            v=((5*S+4*(S-2*T))*pow(10,-1,P))%P
            pair=(v,(S-v)%P)
            assert a==roots[q] or (a+roots[q])%q==0
            if X==0 and q==41:
                assert sorted(pair)==[0,9]
            pairs.append(pair if a==roots[q] else pair[::-1])
        t2=0 if X%2==0 else 10
        ans[name]=[(t2,*pairs),(t2,*(p[::-1] for p in pairs))]
    return ans


def screen(level,sizes,mat,allowed,deg,packet):
    d=len(sizes)
    T2=core.fmat(mat[2])
    I=core.fmat(np.eye(d,dtype=np.int64))
    sparse={q:csr_matrix(M) for q,M in mat.items()}
    for q,r in combinations(mat,2):
        assert (sparse[q]@sparse[r]-sparse[r]@sparse[q]).nnz==0
    ss=[]
    for t in (0,10):
        W=core.null_basis(nmod_mat(d+1+deg.shape[0],d,list((T2-t*I).entries())
                                    + list(map(int,sizes))+deg.ravel().tolist(),P))
        if W.ncols():
            ss.append(((t,),W))
    for q in QS[1:]:
        l,r=core.fmat(mat[q]),core.fmat(mat.get(-q,mat[q]))
        grouping=defaultdict(list)
        for a,b in sorted(allowed[q]):
            grouping[a].append(b)
        new=[]
        for key,W in ss:
            for a,bs in grouping.items():
                V=core.intersect(W,a,l)
                if V.ncols():
                    for b in bs:
                        U=core.intersect(V,b,r)
                        if U.ncols():
                            new.append((key+((a,b),),U))
        ss=new
    expected={k:name+("/bar" if j else "") for name in CASES[level] for j,k in enumerate(packet[name])}
    assert len(expected)==2*len(CASES[level])
    got={k:W.ncols() for k,W in ss}
    assert len(got)==len(ss) and got=={k:1 for k in expected}, (level,got,expected)
    print("PASS level",level,sorted(expected.values()),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--level",action="append",choices=tuple(CASES))
    args=p.parse_args()
    if not __debug__:
        p.error("Run without python -O; assertions are rejecting checks.")
    with args.archive.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==core.DIGEST
    allowed=reduction_reference()
    units,gen=COMMON.read_archive(args.archive)
    COMMON.unit_check(units)
    b=COMMON.BASIS
    assert all(COMMON.is_integral(BR.conjugate_order(a)) and BR.conjugate_order(BR.conjugate_order(a))==a for a in b)
    assert all(BR.conjugate_order(COMMON.qprod(a,c))==COMMON.qprod(BR.conjugate_order(a),BR.conjugate_order(c)) for a,c in product(b,repeat=2))
    both,roots={},{}
    for q in QS:
        r=COMMON.verify_ideals(q,gen[q])
        both[q]=gen[q]
        if q not in core.INERT:
            roots[q]=(2*r-1)%q
            both[-q]=[BR.conjugate_order(g) for g in gen[q]]
            assert (r+COMMON.verify_ideals(q,both[-q]))%q==1
    packet=known(roots)
    data=(ROOT/"research/data/signature-3511-degeneracy-ideals.txt").read_text().splitlines()
    neighbours=list(map(literal_eval,data))
    assert len(neighbours)==2
    COMMON.PRIMES=LABELS
    for level in args.level or CASES:
        a,b=map(int,level)
        l3=BR.projective_action(COMMON.Ring(3**a),COMMON.W,units,both)
        l5=BR.projective_action(chart5(b),omega5(b),units,both)
        sizes,mat=BR.orbits_and_matrices(l3,l5)
        assert len(sizes)==core.ORBIT_COUNTS[level]
        deg=degeneracies(level,sizes,mat,units,both,neighbours)
        screen(level,sizes,mat,allowed,deg,packet)


if __name__=="__main__":
    main()
