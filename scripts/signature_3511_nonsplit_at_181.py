"""Check the residue reduction used for the nonsplit-CM endpoint."""
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory


def main():
    p=181
    assert p%3==1 and pow(5,(p-1)//3,p)==1
    assert pow(33,(p-1)//2,p)==1 and pow(p%11,5,11)==1
    assert (p+1)%11!=0 and (p-1)%11!=0
    assert [x for x in range(p) if (x*x-x-1)%p==0]==[14,168]
    with TemporaryDirectory(prefix="beal181-") as tmp:
        prog=Path(tmp)/"trace"
        subprocess.run(["c++","-std=c++17","-O3",str(Path(__file__).with_name("signature_3511_trace_pairs.cpp")),"-o",str(prog)],check=True)
        out=subprocess.run([prog,"--profiles"],input="181\n",text=True,check=True,capture_output=True).stdout.splitlines()
    found=[]
    for row in out[:-1]:
        tag,q,X,Y,S,B=row.split()
        assert tag=="PROFILE" and int(q)==p
        X,Y,S,B=map(int,(X,Y,S,B))
        if S%11==B%11==0:
            found.append((X,Y,S,B))
    assert found==[(1,0,-44,484)]
    print("PASS: the nonsplit CM profile (0,0) mod 11 forces Y=0 mod 181 and a cubic-residue X")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without python -O; assertions are rejecting checks.")
    main()
