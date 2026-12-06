#!/usr/bin/env python3
"""Independent arithmetic audit of the (3,5,7) local Hecke trace filters.

Reads a pinned public PVT data file and the author companion as data. The
ordinary counts come from our separate simple C++ program. No downloaded
source code or companion program is executed.
"""

import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
from pathlib import Path
import re
from zipfile import ZipFile

from quintic_cofactor_orbit_replay import factor
from signature_357_prime29_replay import ARCHIVE_SHA, eval_pair, hash_file, mul, remainder


DATA_SHA = "cc73ca915d3b25fe4def2b323b93bdc0fcdc46bbd560f16193af4dbdfae08ba5"
PRIMES = (11,13,17,19,29,31,41,59,61,71,79,89,101,109,131,139,149,151)
PHI15 = (1,-1,0,1,-1,1,0,-1,1)


def parse_poly(s):
    s = re.sub(r"\s+", "", s)
    token = r"([+-]?)(?:(?:(\d+)\*)?x(?:\^([12]))?|(\d+))"
    matches = list(re.finditer(token, s))
    assert "".join(x.group(0) for x in matches) == s
    p = [0,0,0]
    for m in matches:
        sign, coeff, exp, constant = m.groups()
        p[0 if constant is not None else int(exp or 1)] += (
            (-1 if sign == "-" else 1)*int(constant or coeff or 1))
    while p and p[-1] == 0:
        p.pop()
    assert p and p[-1] == 1
    return tuple(p)


def data_rows(path):
    assert hash_file(path) == DATA_SHA
    data = Path(path).read_text()
    pattern = r"<(\d+),\s*\[([^\]]*)\],\s*\[([^\]]*)\],\s*\[([^\]]*)\]>"
    result = {}
    for q,*groups in re.findall(pattern,data):
        assert int(q) not in result
        result[int(q)] = [tuple(parse_poly(s) for s in g.split(",")) for g in groups]
    assert len(result) == 37 and sum(len(g) for gs in result.values() for g in gs) == 6253
    return result


def ordinary_counts(rows, counts_path):
    actual, parameters = defaultdict(list), defaultdict(set)
    for l,t,n1,n2,split in (map(int,line.split()) for line in Path(counts_path).read_text().splitlines()):
        assert l in PRIMES and 2 <= t < l and t not in parameters[l]
        parameters[l].add(t)
        assert split == (l%5 in (1,4))
        if split:
            T = l+1-n1
            B, rem = divmod(T*T-(l*l+1-n2),2)
            assert rem == 0
            N = B-2*l
            if T*T == 4*N:
                assert T%2 == 0
                p = (-T//2,1)
            else:
                p = (N,-T,1)
        else:
            T = l*l+1-n2
            assert T%2 == 0
            p = (-T//2,1)
        actual[l].append(p)
    for l in PRIMES:
        assert parameters[l] == set(range(2,l))
        assert Counter(actual[l]) == Counter(rows[l][0]), l
    return actual


def mult15(a,b):
    out = [0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return remainder(out,PHI15,7)


def annihilates(poly,v):
    a = []
    for x in reversed(poly):
        a = mult15(a,v)
        if a:
            a[0] = (a[0]+x)%7
        else:
            a = [x%7]
        while a and a[-1] == 0:
            a.pop()
    return not a


def degenerate_values(l):
    """Jacobi sums (38),(39), Tate-normalized, in F7[Z]/Phi_15."""
    degree = next(d for d in (1,2,4) if pow(l,d,15)==1)
    d = next(a for a in range(2,l) if pow(a,(l-1)//2,l) == l-1) if degree > 1 else 0
    order = l**degree-1
    assert order%15 == 0
    one = (1,)+(0,)*(degree-1)
    zero = (0,)*degree

    def fp2_power(a,n):
        out = (1,0)
        while n:
            if n&1:
                out = mul(out,a,l,d)
            a = mul(a,a,l,d)
            n >>= 1
        return out

    if degree == 4:
        tower = next(a for a in product(range(l),repeat=2)
                     if a!=(0,0) and fp2_power(a,(l*l-1)//2)!=(1,0))

    def pairadd(a,b):
        return tuple((x+y)%l for x,y in zip(a,b))

    def times(a,b):
        if degree == 1:
            return (a[0]*b[0]%l,)
        if degree == 2:
            return mul(a,b,l,d)
        re = pairadd(mul(a[:2],b[:2],l,d),mul(tower,mul(a[2:],b[2:],l,d),l,d))
        im = pairadd(mul(a[:2],b[2:],l,d),mul(a[2:],b[:2],l,d))
        return re+im

    def power(a,n):
        out = one
        while n:
            if n&1:
                out = times(out,a)
            a = times(a,a)
            n >>= 1
        return out

    prime_divs = [q for q,_ in factor(order)]
    g = next(a for a in product(range(l),repeat=degree)
             if a != zero and all(power(a,order//q)!=one for q in prime_divs))
    logs, a = {}, one
    for k in range(order):
        logs[a] = k%15
        a = times(a,g)
    assert len(logs) == order and a == one
    bins = [[0]*15 for _ in range(4)]
    for a,i in logs.items():
        if a == one:
            continue
        j = logs[tuple((x-y)%l for x,y in zip(one,a))]
        for row,(s,t) in zip(bins,((2,-8),(-6,8),(2,8),(10,-8))):
            row[(s*i+t*j)%15] += 1
    values = [set(),set()]
    for u in range(1,l):
        k = logs[(u,)+(0,)*(degree-1)]
        for j,h in enumerate((3,5)):
            v = [0]*15
            for i in range(15):
                v[(i-h*k)%15] -= bins[2*j][i]
                v[(i+h*k)%15] -= bins[2*j+1][i]
            values[j].add(tuple(remainder(v,PHI15,7)))
    return values


def archive_arrays(path):
    assert hash_file(path) == ARCHIVE_SHA
    with ZipFile(path) as z:
        manifest = next(n for n in z.namelist() if n.endswith("/inputs/REPLAY_FILE_MAP.json"))
        prefix = manifest.removesuffix("inputs/REPLAY_FILE_MAP.json")
        rows = json.loads(z.read(manifest))["files"]
        item, = [r for r in rows if r["path"].endswith("/p7_level33_mod7_intersection.c")]
        raw = z.read(prefix+item["source"]["path"])
        assert len(raw) == item["bytes"] and hashlib.sha256(raw).hexdigest() == item["sha256"]
    return {key:tuple(map(int,re.findall(r"\d+",val))) for key,val in
            re.findall(r"static const unsigned char (A\w+)\[\]=\{(.*?)\};",raw.decode(),re.S)}


def resolve_boundary_values(values):
    """Extract the F49 values independently from both cyclotomic components."""
    factors = [(*c,1) for c in product(range(7),repeat=4)
               if not remainder(PHI15,(*c,1),7)]
    assert len(factors)==2
    # Each factor has no divisor of degree one or two, hence is irreducible.
    assert all(remainder(f,(*cs,1),7) for f in factors for degree in (1,2)
               for cs in product(range(7),repeat=degree))
    # sqrt(3) = 3*(1+2*(zeta^3+zeta^12)); (1+2*(zeta^3+zeta^12))^2=5.
    sigma = [0]*13
    sigma[0], sigma[3], sigma[12] = 3,6,6
    ss = mult15(sigma,sigma)
    assert ss == [3]
    out = set()
    for q in factors:
        embedded = {}
        for a,b in product(range(7),repeat=2):
            x = [v*b for v in sigma]
            x[0] += a
            embedded[tuple(remainder(x,q,7))] = (a,b)
        assert len(embedded)==49
        for x in values:
            a,b = embedded[tuple(remainder(x,q,7))]
            out.update(((a,b),(a,-b%7)))
    return out


def filter_roots(l, ordinary, boundary):
    split = l%5 in (1,4)
    norm = l if split else l*l
    relative_degree = 1
    while pow(norm,relative_degree,15) != 1:
        relative_degree += 1
    assert relative_degree in (1,2)
    out = {((norm+1)%7,0),(-(norm+1)%7,0)}
    for a in range(7):
        for b in range(7):
            u = (a,b)
            v = u
            if relative_degree==2:
                c,d = mul(u,u,7,3)
                v = ((c-2*norm)%7,d)
            if any(eval_pair(p,u,7,3)==(0,0) for p in ordinary) or v in boundary:
                out.add(u)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvt-data",required=True)
    parser.add_argument("--ordinary-counts",required=True)
    parser.add_argument("--companion-zip",required=True)
    args = parser.parse_args()
    rows = data_rows(args.pvt_data)
    ordinary = ordinary_counts(rows,args.ordinary_counts)
    n = sum(map(len,ordinary.values()))
    arrays = archive_arrays(args.companion_zip)
    jacobi = 0
    for l in PRIMES:
        boundary = set()
        for k,vs in enumerate(degenerate_values(l),1):
            for v in vs:
                assert any(annihilates(p,v) for p in rows[l][k]), (l,k,v)
                jacobi += 1
            direct = resolve_boundary_values(vs)
            supplied = {u for u in product(range(7),repeat=2)
                        if any(eval_pair(p,u,7,3)==(0,0) for p in rows[l][k])}
            assert direct == supplied, (l,k,direct,supplied)
            boundary.update(direct)
        needed = filter_roots(l,ordinary[l],boundary)
        key = "AF7" if l in (13,17) else ("A139" if l in (149,151) else f"A{l}")
        archived = {(a,b) for a in range(7) for b in range(7)
                    if eval_pair(arrays[key],(a,b),7,3)==(0,0)}
        if l==131:
            assert needed-archived == {(1,0)} and archived-needed == {(4,0)}
            assert all(eval_pair(arrays["A139"],(a,b),7,3)==(0,0)
                       for a in range(7) for b in range(7))
        else:
            assert archived == needed, (l,archived-needed,needed-archived)
        if l in (13,17):
            assert all(b==0 for a,b in needed)
        print(f"ell={l}: {len(needed)} admissible F49 values", " (repair needed)" if l==131 else "")
    print(f"{n} exact ordinary rows, {jacobi} exact mod-7 Jacobi values; "
          "all 18 local filters cover the allowed F49 traces after repair")


if __name__ == "__main__":
    main()
