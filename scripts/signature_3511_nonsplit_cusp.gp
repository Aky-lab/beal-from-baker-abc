remp(a,b)=divrem(a,b)[2];
exq(a,b)={my(v=divrem(a,b)); if(v[2]!=0,error("nonexact",a,b,v));v[1]};
monic(a)=a/pollead(a);
cantor(F,D,E)={
 my(u=D[1],v=D[2],a=E[1],b=E[2],M=gcdext(u,a),N=gcdext(M[3],v+b),dd=N[3], U,V);
 U=monic(exq(u*a,dd^2));
 V=remp(exq(M[1]*N[1]*u*b+M[2]*N[1]*a*v+N[2]*(v*b+F),dd),U);
 while(poldegree(U)>2,
  U=monic(exq(F-V^2,U)); V=remp(-V,U)
 );
 if(remp(F-V^2,U)!=0,error("Mumford failed"));
 [U,V]
};
mc(F,D,n)={
 my(M=[1,0]);
 if(n<0,D[2]=-D[2];n=-n);
 while(n>0,
  if(n%2,M=cantor(F,M,D));
  n=n\2;
  if(n>0,D=cantor(F,D,D))
 );
 M
};
initcurve(Z)={
 my(F=16*x^6-(1416+216*Z)*x^4-(6736+3160*Z)*x^3-(2286+17901*Z)*x^2+(26016-38154*Z)*x-56143+25623*Z,
 r0=Z-5, A=subst(deriv(F),x,r0), o=sum(j=1,6,polcoef(subst(F,x,x+r0),j)*x^(6-j)), M=A^4*subst(o,x,x/A));
 if(pollead(M)!=1,error("not monic"));
 my(us=[7-5*Z,(-16+5*Z)/2,(1-11*Z)/4,(5-6*Z)/4],
    ws=[0,(14040-8640*Z)/8,(2916-2592*Z)/64,(1452-1144*Z)/64]);
 my(Pt=concat([[x,4*A^2]],vector(4,j,
  if(us[j]==r0,[1,0],[x-A/(us[j]-r0),A^2*ws[j]/(us[j]-r0)^3]))));
 if(sum(i=1,#Pt,remp(M-Pt[i][2]^2,Pt[i][1])!=0),error("bad points",Pt));
 [M,Pt]
};
mkpair(f,c,de,v)={
 my(A=v[1],B=v[2],R=v[3], a=subst(R,x,c), U=monic(a*x^2 + de*subst(deriv(R),x,c)*x+de^2),
    j=lift(c+de/Mod(x,U)), Ac=remp(subst(A,x,j),U), Bc=remp(subst(B,x,j),U),
    y=lift(Mod(j-v[4]-Ac,U)/Mod(Bc,U)*Mod(x^3,U)*4/(v[5]*v[6]^3)));
 if(remp(f-y^2,U)!=0,error("bad cusp divisor"));
 [U,y]
};
run()={
 my(Z=Mod(z,z^2-z-1),a=2*Z-1, h0=Mod(h,h^2-33));
 my(V=apply(r->(r[1]+a*r[2])/r[3],readvec("research/data/signature-3511-line-model.txt")),
    R=Polrev(concat(V[36..39],[1])), A=Polrev(V[6..18]),B=Polrev(V[19..28]),
    c0=V[29], ga=(208284-47181*Z)/885529,r0=Z-5,
    A0=57834*Z-93798, F=initcurve(Z)[1]);
 my(v=[A,B,R,c0,A0,ga]);
 my(u=(-8664859629*a+68343117843)/69786769432, i=(733651605-479441079*a)/69786769432,
    w=(-9882520652271051+10149175659160791*a)/123596416296699056,
    k=(-9682811403773535+4430841759103671*a)/123596416296699056,
    L=x^2+(u+i*h0)*x+w+k*h0, M=x^2+(u-i*h0)*x+w-k*h0);
 if(L*M!=R,error("bad split R"));
 v[3]=L; my(U=mkpair(F,ga*r0,A0*ga,v));
 v[3]=M; my(V0=mkpair(F,ga*r0,A0*ga,v));
 V0[2]=-V0[2];
 my(D=cantor(F,U,V0), Fb=33^5*subst(F,x,x/33), EE=[33^poldegree(D[1])*subst(D[1],x,x/33),
                        33^2*h0*subst(D[2],x,x/33)]);
 my(K0=apply(y->sum(i=0,poldegree(y),polcoef(lift(polcoef(y,i)),0,h)*x^i),EE));
 if(K0!=EE || remp(Fb-K0[2]^2,K0[1])!=0,error("bad twist descent"));
 my(ans=vector(2,i,vector(poldegree(K0[i])+1,j,lift(polcoef(K0[i],j-1)))));
 if(ans!=readvec("research/data/signature-3511-nonsplit-cusp.txt"),error("wrong cusp coordinates"));
 print("PASS: degree-two cusp difference descends to the exact 33-twist divisor");
};
iferr(run(),E,print(E);quit(1));quit(0);
