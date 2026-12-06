/* Verify the polynomials for the degree-twelve fields of ghost lines. */
run()={
 my(Z=Mod(z,z^2-z-1), alpha=2*Z-1,
     V=apply(v->(v[1]+alpha*v[2])/v[3],readvec("research/data/signature-3511-line-model.txt")),
     f=Polrev(concat(V[1..5],[0,1])), A=Polrev(V[6..18]), B=Polrev(V[19..28]),
     c=V[29], k0=V[30], k1=V[31], S=Polrev(concat(V[32..33],[1])),
     T=Polrev(concat(V[34..35],[1])), R=Polrev(concat(V[36..39],[1])),
     d=x-c,K=nfinit(z^2-z-1));
 for(j=1,2,
   my(h=[1/9,9][j], P=(1-h)*k0*S^5*T+h*k1*R^3+h*(h-1)*d);
   if(poldegree(P)!=12 || poldisc(P)==0 || poldegree(gcd(P,B*d))!=0 ||
      (A-h*d)^2-f*B^2!=P*d,error("invalid specialization",h));
   my(C=nffactor(K,P));
   if(matsize(C)[1]!=1 || C[1,2]!=1,error("not an irreducible degree-twelve field",h));
   print("PASS: H=",h," gives the exact degree-twelve field of a ghost line");
 );
};
iferr(run(),E,print(E);quit(1));quit(0);
