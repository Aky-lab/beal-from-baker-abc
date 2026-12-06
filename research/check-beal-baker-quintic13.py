#!/usr/bin/env python3
"""Build/replay the entire signed modular sieve and check the remaining cubes."""
import argparse
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile

H = 10**51
BMAX, CMAX = 15_848_931_924, 8376
Q = (9,7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223)
assert BMAX**5 < H <= (BMAX+1)**5 and CMAX**13 < H <= (CMAX+1)**13
assert 2**90 + 2**90 == 128**13
assert all(math.gcd(q, r) == 1 for i, q in enumerate(Q) for r in Q[:i])
CUBES = {q:{pow(x,3,q) for x in range(q)} for q in Q}
POWERS = {q:[pow(x,5,q) for x in range(q)] for q in Q}

def keep(c, s, b):
    return math.gcd(c,b) == 1 and all(
        (s*pow(c,13,q)-POWERS[q][b%q])%q in CUBES[q] for q in Q)

def nontrivial_cube(n):
    n = abs(n)
    if n < 8:
        return False
    lo, hi = 2, 1 << ((n.bit_length()+2)//3)
    while lo < hi:
        m = (lo+hi)//2
        if m**3 < n:
            lo = m+1
        else:
            hi = m
    return lo**3 == n

def read(raw):
    lines = raw.decode("ascii").splitlines()
    tag,*values = lines[-1].split()
    if tag != "summary":
        raise RuntimeError("no run summary")
    start,end,rows,nodes,amount = map(int, values)
    candidates = []
    for line in lines[:-1]:
        tag,*values = line.split()
        if tag != "candidate":
            raise RuntimeError("unexpected certificate row")
        c,s,b = map(int, values)
        if not (start <= c <= end and s in (-1,1) and 2 <= b <= BMAX and keep(c,s,b)):
            raise RuntimeError("invalid candidate row")
        candidates.append((c,s,b))
    if rows != 2*(end-start+1) or len(set(candidates)) != amount or len(candidates) != amount:
        raise RuntimeError("incomplete or duplicated summary")
    return (start,end,rows,nodes,amount),candidates

def verify(raw):
    info, candidates = read(raw)
    if info != (2,8376,16750,11626850484,1335):
        raise RuntimeError(f"unexpected complete-run coverage {info}")
    if hashlib.sha256(raw).hexdigest() != "9f804498f1e784ccab5960e47e2ba0b22a731002288caf1b3453d94cd135bbea":
        raise RuntimeError("regenerated certificate differs")
    for c,s,b in candidates:
        a3=s*c**13-b**5
        if abs(a3)<H and nontrivial_cube(a3):
            raise RuntimeError(f"primitive cube found: {(c,s,b)}")
    print(f"{info[2]} signed base classes, {info[3]} wheel residues, {info[4]} exact cube checks, zero solutions")

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--threads",type=int,default=4)
    parser.add_argument("--certificate",type=Path,help="Check a saved transcript only; omit to regenerate it.")
    args=parser.parse_args()
    if args.certificate is not None:
        verify(args.certificate.read_bytes())
        return
    if args.threads < 1:
        raise SystemExit("use at least one thread")
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/"q13-sieve"
        src=Path(__file__).with_name("check-beal-baker-quintic13.cpp")
        subprocess.run(["g++","-std=c++17","-O3","-fopenmp",src,"-o",exe],check=True)
        env=dict(os.environ,OMP_NUM_THREADS=str(args.threads))
        info, small=read(subprocess.check_output([exe,"2","101","10000"],env=env))
        assert info[:3]==(2,101,200)
        naive=[(c,s,b) for c in range(2,102) for s in (-1,1)
               for b in range(2,10001) if keep(c,s,b)]
        if sorted(small) != sorted(naive):
            raise RuntimeError("independent direct rectangle disagrees")
        print(f"direct rectangle control: 1,999,800 signed pairs, {len(small)} modular survivors",flush=True)
        verify(subprocess.check_output([exe],env=env))

if __name__=="__main__":
    main()
