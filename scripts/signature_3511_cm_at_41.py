"""Verify the CM fingerprint at 41 forces X divisible by 41."""
from signature_3511_exact_level import point_counts

p=41


def main():
    roots=[r for r in range(p) if (r*r-r-1)%p==0]
    assert roots==[7,35] and pow(p,5,11)==10 and p%5==1
    assert (p+1)%11!=0
    survivors=[]
    for X in range(p):
        for Y in range(p):
            if (pow(X,5,p)+pow(Y,3,p))%p==0:
                # (0,0) forbidden by primitivity. At any other such pair
                # nodal semisimplified Frobenius has two equal traces.
                continue
            n1,n2=point_counts(p,X,Y)
            S=p+1-n1
            B=S*S-(p*p+1-n2)
            assert B%2==0
            if (S%11,(B//2)%11)==(9,5):
                survivors.append((X,Y))
    assert survivors and all(X==0 and Y!=0 for X,Y in survivors)
    print("PASS: CM-compatible residues require X=0 mod 41:",survivors)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without python -O; assertions are rejecting checks.")
    main()
