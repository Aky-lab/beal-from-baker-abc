/* Enclosed 19-adic Abel logarithms, via checked quadratic CRT/Cantor charts. */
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
cantor(F,D,E,{dbl=0},{p=19})={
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
 if(sum(i=1,#Pt,valuation(remp(M-Pt[i][2]^2,Pt[i][1]),19)<5),error("bad points",Pt));
 [M,Pt]
};
padphi(p,r,k)={
 my(z=r,M=p);for(j=1,k-1,z+=M*lift(Mod(-(z^2-z-1)/M,p)/Mod(2*z-1,p));M*=p);
 if((z^2-z-1)%M,error("Hensel root failed"));
 z+O(p^k)
};
res(a,p)=lift(Mod(lift(a),p));
getroot(U,c,p)={
 my(a=polcoef(U,1), b=polcoef(U,0), s=sqrt(a^2-4*b), u=(-a+s)/2);
 if(res(u,p)!=c,u=(-a-s)/2);
 if(res(u,p)!=c || padicprec(u,p)<5,error("wrong root or precision",c,U));
 if(valuation(subst(U,x,u),p)<3,error("root precision"));u
};
calc(p,r,N)={
 my(Z=padphi(p,r,70), D=initcurve(Z),F=D[1],pts=D[2],resF=sum(i=0,5,Mod(res(polcoef(F,i),p),p)*x^i), J=matid(2), ans=[]);
 if(poldisc(resF)==0,error("bad reduction",p,r));
 for(i=0,p-1,if(subst(resF,x,i)!=0 && issquare(subst(resF,x,i)),ans=concat(ans,[i]);if(#ans==2,break)));
 if(#ans!=2,error("not enough chart points"));
 my(R1=[x-ans[1],sqrt(subst(F,x,ans[1]))],R2=[x-ans[2],sqrt(subst(F,x,ans[2]))],
    E=cantor(F,R1,R2),out=[]);
 for(i=1,2,
  my(P=pts[if(i==1,1,3)],K=mc(F,P,N), M=cantor(F,K,E), ll=[0,0]);
  if(poldegree(M[1])!=2,error("wrong translated chart"));
  for(j=1,2,
   my(c=ans[j],w=getroot(M[1],c,p),v=subst(M[2],x,w),y=if(j==1,R1[2],R2[2]));
   if(valuation(w-c,p)<1 || valuation(v-y,p)<1 || valuation(y,p)!=0 ||
      padicprec(v,p)<5 || padicprec(y,p)<5,error("not same disk or low precision"));
   ll+=((w-c)/(2*y*p*N))*[1,c]
  );
  if(padicprec(ll,p)<2,error("log precision exhausted"));
  out=concat(out,[apply(a->res(a,p),ll)])
 );
 my(rr=readvec("research/data/signature-3511-line-model.txt"), V=apply(a->(a[1]+(2*Z-1)*a[2])/a[3],rr),
    ga=(208284-47181*Z)/885529, c=V[29],Au=sum(i=0,12,V[6+i]*c^i),
    u=c/ga,u0=Z-5, dY=sum(i=1,6,i*polcoef(16*x^6-(1416+216*Z)*x^4-(6736+3160*Z)*x^3-(2286+17901*Z)*x^2+(26016-38154*Z)*x-56143+25623*Z,i)*u0^(i-1)),
    Yu=4*sum(i=0,12,V[6+i]*c^i)/sum(i=0,9,V[19+i]*c^i)/ga^3, XQ=dY/(u-u0),YQ=dY^2*Yu/(u-u0)^3,
    tang=(-2*dY*ga*Au/(c-ga*u0)^2)/(2*YQ)*[1,XQ]);
 if(res(XQ,p)!=16 || valuation(ga,p)!=0 || valuation(c-ga*u0,p)!=0 || valuation(2*Au,p)!=0 ||
    valuation(dY,p)!=0 || valuation(YQ,p)!=0 || valuation(tang[1],p)!=0 || padicprec(tang,p)<2 ||
    valuation(subst(F,x,XQ)-YQ^2,p)<5,error("bad cusp tangent"));
 print("place ",r," auxiliary ",ans," generator logs/p ",out," t tangent ",apply(a->res(a,p),tang));
 [out[1],out[2],apply(a->res(a,p),tang)]
};
run()={
 my(U=calc(19,5,406),V=calc(19,15,480), M=matrix(4,3,i,j,Mod(if(i<=2,U[j][i],V[j][i-2]),19)));
 print(M);
 if(lift(M)!=[4,1,10;12,8,8;2,4,17;18,0,6] || matrank(M)!=3,error("wrong determinant"));
 my(T=[1,0;16,0;0,1;0,16], B=concat(M[,1..2],T));
 if(matdet(B)!=Mod(14,19),error("paired cusp tangents are not transverse"));
 print("PASS: independent log plane and paired cusp tangent plane, determinant 14 mod 19");
};
iferr(run(),E,print(E);quit(1));quit(0);
