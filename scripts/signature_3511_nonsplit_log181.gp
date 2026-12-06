remp(a,b)=divrem(a,b)[2];
require(a,p)={
 if(a==0 || valuation(a,p)>=padicprec(a,p),error("precision does not certify a nonzero denominator",a))
};
excert(a,b,p)={
 my(q=divrem(a,b));
 if(valuation(q[2],p)<5 || padicprec(q[1],p)<5,error("inadequate exact-division precision"));
 q[1]
};
invp(a,b,p)={
 my(r=remp(a,b), u=polcoef(r,0),v=polcoef(r,1));
 if(poldegree(b)==1,require(u,p);return(1/u));
 if(poldegree(b)!=2,error("inverse modulus degree"));
 my(c=polcoef(b,1),d=polcoef(b,0),n=u*u-c*u*v+d*v*v);
 require(n,p);
 (u-c*v-v*x)/n
};
cantor(F,D,E,{dbl=0},{p=181})={
 my(u=D[1],v=D[2],a=E[1],b=E[2],U,V);
 if(poldegree(u)==0,return(E));
 if(poldegree(a)==0,return(D));
 if(dbl,
  if(D!=E,error("doubling mismatch"));
  U=u^2;
  V=v+u*remp(excert(F-v*v,u,p)*invp(2*v,u,p),u),
  U=u*a;
  V=v+u*remp((b-v)*invp(u,a,p),a)
 );
 if(poldegree(V)>=poldegree(U),error("bad CRT degrees"));
 if(poldegree(U)>2,
  if(poldegree(U)==4,require(polcoef(V,3),p));
  my(q=excert(F-V^2,U,p), z=pollead(q));
  require(z,p);
  U=q/z; V=remp(-V,U);
 );
 if(poldegree(U)!=2 || padicprec(U,p)<5 || padicprec(V,p)<5 ||
    valuation(remp(F-V^2,U),p)<5,error("invalid reduced chart"));
 [U,V]
};
mc(F,D,n)={
 my(M=[1,0]);
 while(n>0,if(n%2,M=cantor(F,M,D));n=n\2;if(n>0,D=cantor(F,D,D,1)));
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
 if(sum(i=1,#Pt,valuation(remp(M-Pt[i][2]^2,Pt[i][1]),181)<5),error("bad points",Pt));
 [M,Pt]
};
padphi(p,r,k)={
 my(z=r,M=p);for(j=1,k-1,z+=M*lift(Mod(-(z^2-z-1)/M,p)/Mod(2*z-1,p));M*=p);
 z+O(p^k)
};
res(a,p)=lift(Mod(lift(a),p));
getroot(U,c,p)={
 my(a=polcoef(U,1), b=polcoef(U,0), s=sqrt(a^2-4*b), u=(-a+s)/2);
 if(res(u,p)!=c,u=(-a-s)/2);
 if(res(u,p)!=c,error("wrong root",c,U));
 if(valuation(subst(U,x,u),p)<3,error("root precision"));u
};

ftan(p,Z,h0)={
 my(r=res(Z,p),hz=res(h0,p),K=ffgen(ffinit(p,2,'w),'w),z=(K^0)*r,a=2*z-1,h=K^0*hz,
   c0=z-5,A0=57834*z-93798, ga=(208284-47181*z)/885529,
   V=apply(j->(j[1]+a*j[2])/j[3],readvec("research/data/signature-3511-line-model.txt")),
   f=Polrev(concat(V[1..5],[0,1])), A=Polrev(V[6..18]), B=Polrev(V[19..28]),c=V[29],
   u=(-8664859629*a+68343117843)/69786769432, i=(733651605-479441079*a)/69786769432,
   w=(-9882520652271051+10149175659160791*a)/123596416296699056,
   k=(-9682811403773535+4430841759103671*a)/123596416296699056,
   R=x^2+(u+i*h)*x+w+k*h, roots=polrootsmod(R,K), ans=[0,0]);
 if(#roots!=2,error("expected two simple x roots"));
 for(j=1,2,
   my(x0=roots[j],y0=(x0-c-subst(A,x,x0))/subst(B,x,x0),
      xx=x0+e+O(e^7), yy=y0*sqrt(subst(f,x,xx)/y0^2),
      H=(subst(A,x,xx)+subst(B,x,xx)*yy)/(xx-c), q=1-1/H,
      d=q/e^3);
   if(valuation(q,e)!=3 || polcoef(yy,0,e)!=y0,error("bad branch formal series",q));
   my(w0=-ga*(xx-ga*c0)/(8*A0*yy),w1=-ga^2/(8*yy));
   ans+=[polcoef(w0/d,2,e),polcoef(w1/d,2,e)]
 );
 for(i=1,#ans,if(sum(j=0,p-1,ans[i]==K^0*j)!=1,error("tangent not rational over residue field")));
 apply(v->sum(j=0,p-1,j*(v==K^0*j)),ans)
};
calc(p,r,N)={
 my(Z=padphi(p,r,80), h0=sqrt(33+O(p^80)),
  D=initcurve(Z),F=D[1], pts=D[2], A0=57834*Z-93798,
  data=readvec("research/data/signature-3511-nonsplit-cusp.txt"), Us=Polrev(apply(t->subst(t,'z,Z),data[1])),
  Vs=Polrev(apply(t->subst(t,'z,Z),data[2])),
  G=[subst(Us,x,33*x)/33^2,subst(Vs,x,33*x)/(33^2*h0)],
  resF=sum(i=0,5,Mod(res(polcoef(F,i),p),p)*x^i), aux=[]);
 if(valuation(remp(F-G[2]^2,G[1]),p)<5,error("bad anti-invariant class"));
 for(i=0,p-1,
  if(subst(resF,x,i)!=0 && issquare(subst(resF,x,i)),aux=concat(aux,[i]);if(#aux==2,break))
 );
 my(R1=[x-aux[1],sqrt(subst(F,x,aux[1]))], R2=[x-aux[2],sqrt(subst(F,x,aux[2]))],
    E=cantor(F,R1,R2), Q=mc(F,G,N), H=cantor(F,Q,E),v=[0,0]);
 for(j=1,2,
  my(c=aux[j], ww=getroot(H[1],c,p), y=if(j==1,R1[2],R2[2]));
  if(valuation(ww-c,p)<1 || valuation(subst(H[2],x,ww)-y,p)<1,error("wrong place"));
  v+=((ww-c)/(2*y*p*N))*[1,c]
 );
 if(padicprec(v,p)<2,error("log precision exhausted"));
 [res(h0,p),apply(a->res(a,p),v),ftan(p,Z,h0)]
};
run()={
 my(a=calc(181,14,35100),b=calc(181,168,33956));
 if(a!=[24,[147,148],[41,63]] || b!=[24,[25,147],[66,159]],error("wrong log or tangent"));
 my(C=Mod([147,41;148,63;25,66;147,159],181));
 if(matrank(C)!=2,error("rank-one log does not separate the rational parameter"));
 print("PASS: nonzero cusp log and transverse common-parameter tangent (rank-one test only)");
};
iferr(run(),E,print(E);quit(1));quit(0);
