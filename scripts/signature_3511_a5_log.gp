/* Derive a three-place conditional exclusion from the published matching equation.
   Run from the repository root with PARI/GP. No auxiliary data are needed. */
allocatemem(1200000000);
x; w; H; r;
rp = r^4+12*r^2+256;
coeffrows=readvec("research/data/signature-3511-a5-equation.txt");
Fexact=w^11+sum(j=1,11,w^(11-j)*sum(i=1,#coeffrows[j],H^(i-1)*Polrev(coeffrows[j][i],r)));
Fexact=sum(j=0,11,w^j*sum(i=0,13,H^i*Mod(polcoef(polcoef(Fexact,j,w),i,H),rp)));
Dex=polresultant(Fexact,deriv(Fexact,w),w,0);
Rex=gcd(Dex,deriv(Dex,H))/(H^7*(H-1)^7);
Rex=Rex/pollead(Rex,H);
if(poldegree(Rex,H)!=57 || Dex!=pollead(Dex,H)*H^8*(H-1)^8*Rex^2,error("bad discriminant identity"));
F1=subst(Fexact,H,1);
G1=gcd(F1,deriv(F1,w)); G2=gcd(G1,deriv(deriv(F1,w),w));
G1/=pollead(G1,w); G2/=pollead(G2,w);
U=divrem(G1,G2^2,w);
if(U[2] || poldegree(U[1],w)!=1,error("special fibre not linear squared times cubic cubed"));
W0exact=-polcoef(U[1],0,w);
if(F1!=(w-W0exact)^2*G2^3 || subst(subst(deriv(Fexact,H),H,1),w,W0exact)!=0,error("bad cusp node"));
F0=subst(Fexact,H,0); sqf=F0/gcd(F0,deriv(F0,w));
sqf=liftall(sqf/pollead(sqf,w));
print("PASS exact characteristic-zero discriminant and cusp");
exactquo(p,q)={my(k=divrem(p,q,H)); if(k[2],error("not exact"));k[1]};
groundquo(p,q)={Polrev(vector(poldegree(p,w)+1,j,exactquo(polcoef(p,j-1,w),q)),w)};
prem(f,g)={my(m=poldegree(f,w),n=poldegree(g,w),l=pollead(g,w),k=m-n+1); while(f && (m=poldegree(f,w))>=n, f=l*f-pollead(f,w)*w^(m-n)*g;k--);l^k*f};
{my(f=Fexact,g=deriv(Fexact,w), n=poldegree(f,w),m=poldegree(g,w),d=n-m, h=(-1)^(d+1)*prem(f,g),lc=pollead(g,w),c=-lc^d,b,k);
while(h,
  k=poldegree(h,w); print("degree ",k);
  if(k==1, break);
  f=g;g=h;d=m-k;m=k;b=-lc*c^d;
  h=groundquo(prem(f,g),b);
  lc=pollead(g,w); if(d>1,c=exactquo((-lc)^d,c^(d-1)),c=-lc);
);
if(poldegree(h,w)!=1,error("bad last linear"));
L=pollead(h,w)%Rex; B=polcoef(h,0,w)%Rex;
ABexact=[L,B];
print("PASS fraction-free linear subresultant");
}
f=liftall(Fexact); R0=liftall(Rex); AB0=liftall(ABexact); W00=liftall(W0exact);
a5exact=getenv("BEAL_A5_EXACT_MODEL")=="1";
p=181;k=if(a5exact,300,100);Q=p^k;
root(r0)={my(y=r0);for(j=1,10,y=lift(Mod(y,Q)-Mod(y^4+12*y^2+256,Q)/Mod(4*y^3+24*y,Q)));if((y^4+12*y^2+256)%Q,error("bad root"));y};
rem(a,m)={divrem(a,m,H)[2]};
pval(P,rho)={Mod(1,Q)*subst(P,r,rho)};
mons=select(e->11*e[1]+13*e[2]<=118,vector(121,k,[(k-1)%11,(k-1)\11]));
getplace(rh)={
 my(rr=root(rh),F=pval(f,rr),R=pval(R0,rr),A=pval(AB0[1],rr),B=pval(AB0[2],rr),w0=pval(W00,rr),L,modp=Mod(1,p),pr=liftall(R)*modp,pa=liftall(A)*modp,inv,z,hs,zs,eqs,t0,cs,umat,ind,indc,Minv,nb,bs);
 L=gcdext(pa,pr);
 if(poldegree(L[3],H)>0,error("nonunit nodal leading",rh," degree ",poldegree(L[3],H))); L=liftall(L[1]/L[3]);
 inv=rem(Mod(1,Q)*liftall(L),R);
 for(i=1,10,inv=rem(inv*(2-rem(A*inv,R)),R));
 if(rem(A*inv,R)!=1,error("bad inverse lift"));
 z=rem(-B*inv,R);
 if(rem(subst(F,w,z),R) || rem(subst(deriv(F,w),w,z),R) || rem(subst(deriv(F,H),w,z),R),error("bad nodal coordinate"));
 hs=vector(11,i,H^(i-1)*Mod(1,Q));
 zs=vector(11,i,if(i==1,Mod(1,Q),0));for(i=2,11,zs[i]=rem(z*zs[i-1],R));
 umat=matrix(58,#mons);
 for(j=1,#mons,
  cs=rem(hs[mons[j][1]+1]*zs[mons[j][2]+1],R);
  for(i=1,57,umat[i,j]=polcoef(cs,i-1,H));
  umat[58,j]=w0^mons[j][2];
 );
 indc=Vec(matindexrank(liftall(umat)*modp)[2]);
 if(#indc!=58,error("bad rank",rh));
 bs=select(i->!setsearch(Set(indc),i),vector(#mons,i,i));
 if(#bs!=2,error("bad nullity"));
 Minv=matrix(58,58,i,j,umat[i,indc[j]])^-1;
 nb=matrix(#mons,2);
 for(j=1,2,nb[bs[j],j]=Mod(1,Q));my(bcor=-Minv*matrix(58,2,i,j,umat[i,bs[j]]));for(i=1,58,for(j=1,2,nb[indc[i],j]=bcor[i,j]));
 if(umat*nb!=matrix(58,2,m,n,Mod(0,Q)),error("bad lifts"));
 print("basis pivot free indices ",bs);
 my(adj=vector(2,j,sum(i=1,#mons,nb[i,j]*H^mons[i][1]*w^mons[i][2])));
 if(bs!=[59,60],error("unexpected basis order"));
 [F,adj,w0,rr,Q]
};
alist=[25,79,102,156];
localplanes=vector(4,i,getplace(alist[i]));
recip(u,p)={if(lift(u)%p==0,error("nonunit",u));1/u};
helpt(V,k)={polcoef(V,k,w)};
evalpt(f,h,x)={subst(subst(f,H,h),w,x)};
getloc(ind)={
 my(data=localplanes[ind],F=data[1],a=data[2][1],b=data[2][2],w0=data[3],rr=data[4],Q=data[5],one=Mod(1,Q), a118=polcoef(helpt(a,4),6,H),b118=polcoef(helpt(b,4),6,H),N,W,M,MM,H0,invP,can,Hsamples=[],sqt,roots,Ps=[]);
 if(lift(a118)%p==0,error("bad canonical leading"));
 N=deriv(F,w)*(a*deriv(b,H)-b*deriv(a,H))-deriv(F,H)*(a*deriv(b,w)-b*deriv(a,w));
 M=matrix(154,8);my(row=0);
 for(h=2,15,
  my(fh=subst(F,H,h),A=subst(a,H,h),B=subst(b,H,h),v=divrem(subst(N,H,h),fh,w)[2],u);
  if(pollead(fh,w)!=one,error("bad leading"));
  for(i=1,7,u=lift(Mod(B,fh)^(i-1)*Mod(A,fh)^(7-i));for(j=1,11,M[row+j,i]=polcoef(u,j-1,w)));
  u= -lift(Mod(v,fh)^2);for(j=1,11,M[row+j,8]=polcoef(u,j-1,w));row+=11;
 );
 my(ix=Vec(matindexrank(liftall(M)*Mod(1,p))[1]));
 if(#ix!=7,error("nonunique sextic"));
 can=-matrix(7,7,i,j,M[ix[i],j])^-1*vector(7,i,M[ix[i],8])~;
 if(M*concat(can,1)!=vector(154,i,Mod(0,Q))~,error("bad sextic fit"));
 can=Polrev(Vec(can),w);
 if(lift(pollead(can,w))%p==0,error("degree"));
 sqt=one*subst(sqf,r,rr);
 roots=polrootsmod(liftall(sqt),p); if(#roots!=3,error("bad cusp roots"));
 for(j=1,3,
  my(x=one*lift(roots[j]),xx,yy,ff);
  for(k=1,10,x-=subst(sqt,w,x)*recip(subst(deriv(sqt,w),w,x),p));
  xx=evalpt(b,0,x)*recip(evalpt(a,0,x),p);
  yy=evalpt(N,0,x)*recip(evalpt(a,0,x),p)^3;
  if(subst(can,w,xx)!=yy^2,error("bad H0 image"));
  ff=lift(evalpt(deriv(F,w),0,x))%p!=0;
  Ps=concat(Ps,[[xx,yy,ff]]);
 );
 my(kap=-polcoef(polcoef(F,0,w),13,H), h0=recip(kap,p)^6,v0=recip(kap,p)^7,top=a118*h0^6*v0^4,
    x0=polcoef(helpt(b,4),6,H)/a118,
    xprime=(polcoef(helpt(b,9),0,H)-x0*polcoef(helpt(a,9),0,H))*v0^9/top,
    om=-top*h0/v0^10,y0=xprime/om);
 if(subst(can,w,x0)!=y0^2,error("bad H infinity image",[x0,y0]));
 if(#select(v->v[3],Ps)!=1,error("simple cusp count"));
 if(apply(z->z[3],Ps)!=[0,0,1],error("cusp order"));
 [can,[x0,y0],Ps,Q]
};
localsextics=vector(4,ind,getloc(ind));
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
rho=[25,79,102,156];orders=[28745,30608,28745,30608];
/* Evaluate exact finite residues coefficient-by-coefficient in the unramified algebra. */
resQ(u)={my(v=liftint(lift(u)));Mod(1,p)*v};
pv(u)={lift(u)+O(p^k)};
getlog(M,G,N,aux,ct,theta,{raw=0})={
 my(J=cantor(M,aux[1],aux[2]),Q=mc(M,G,N),J1=cantor(M,Q,J),logs=[0,0]);
 for(j=1,2,
  my(U0=ct[j],zx=U0,y0=aux[j][2]);
  for(kk=1,6,zx-=subst(J1[1],x,zx)/subst(deriv(J1[1],x),x,zx));
  if(valuation(zx-U0,p)<1 || valuation(subst(J1[2],x,zx)-y0,p)<1,error("wrong translated residue",j));
  logs+=(zx-U0)/(-y0*p*N)*[U0,1+theta*U0]
 );
 if(padicprec(logs,p)<1,error("log precision exhausted"));
 if(raw,return(logs));
 my(l=apply(t->resQ(t),logs));
 if(sum(j=1,2,poldegree(l[j])>0),error("not rational log",l));
 liftall(l)
};
toD(z,sgn,M,theta)={
 my(u=1/(pv(z[1])-theta),v=sgn*pv(z[2])*u^3);
 if(valuation(subst(M,x,u)-v^2,p)<k-2,error("bad transformed point"));
 [x-u,v]
};
csqrt(d,t,m)={
 my(B=Mod(t,m*Mod(1,p)),deg=poldegree(m,t),z,u,v=0,n);
 for(i=1,deg,
  z=0; for(j=0,deg\2-1,z+=(B^i)^(p^(2*j)));
  if((u=z-z^p)!=0,v=u;break);
 );
 if(v==0,error("no quadratic subfield element"));
 n=lift(v*v);
 if(poldegree(n,t)>0,error("not a ground nonsquare"));
 my(c=sqrt(Mod(liftint(d),p)/polcoef(n,0,t)), y=Mod(liftall(lift(v)*c),m));
 for(i=1,8,y=(y+d/y)/2);
 if(valuation(y^2-d,p)<k-2,error("quadratic Hensel check"));
 y
};
cf(F,i,j)=polcoef(polcoef(F,j,w),i,H);
cuspimages(index,t,modt)={
 my(P=localplanes[index],F=P[1],a=P[2][1],b=P[2][2],w0=P[3]);
 my(Fs=subst(subst(F,H,1+H),w,w+w0), as=subst(subst(a,H,1+H),w,w+w0), bs=subst(subst(b,H,1+H),w,w+w0));
 my(A=pv(cf(Fs,2,0)), B=pv(cf(Fs,1,1)), C=pv(cf(Fs,0,2)), D=csqrt(B^2-4*A*C,t,modt));
 vector(2,sg,
  my(be=(-B+(-1)^sg*D)/(2*C), L=B+2*C*be,
     ga=-sum(j=0,3,pv(cf(Fs,3-j,j))*be^j)/L,
     a1=pv(cf(as,1,0))+be*pv(cf(as,0,1)),
     b1=pv(cf(bs,1,0))+be*pv(cf(bs,0,1)),
     a2=sum(j=0,2,pv(cf(as,2-j,j))*be^j)+ga*pv(cf(as,0,1)),
     b2=sum(j=0,2,pv(cf(bs,2-j,j))*be^j)+ga*pv(cf(bs,0,1)),
     X=b1/a1,Y=(b2-X*a2)*L/a1^2);
   [X,Y]
 )
};
tripimage(index)={
 my(P=localplanes[index],F=P[1],a=P[2][1],b=P[2][2],w0=P[3],
   F1=subst(F,H,1), q=divrem(F1,(w-w0)^2,w)[1], c2=polcoef(q,8,w)/3,
   c1=polcoef(q,7,w)/3-c2^2,c0=polcoef(q,6,w)/3-2*c2*c1-c2^3/3,
   C=w^3+c2*w^2+c1*w+c0, x0, aa, an, N, X, Y);
 if(C^3!=q,error("bad cubic"));
 my(R=polrootsmod(liftall(C),p));if(#R!=1,error("expected unique rational triple cusp"));
 x0=Mod(lift(R[1]),P[5]);
 for(i=1,8,x0-=subst(C,w,x0)/subst(deriv(C,w),w,x0));
 aa=subst(subst(a,H,1),w,x0);an=subst(subst(b,H,1),w,x0);
 N=deriv(F,w)*(a*deriv(b,H)-b*deriv(a,H))-deriv(F,H)*(a*deriv(b,w)-b*deriv(a,w));
 [an/aa,subst(subst(N,H,1),w,x0)/aa^3]
};
unramD(z,sgn,M,theta)={
 my(u=1/(z[1]-theta),v=sgn*z[2]*u^3);
 if(valuation(subst(M,x,u)-v^2,p)<k-2,error("bad node image"));
 [x-u,v]
};
atplace(index)={
 my(dat=localsextics[index],f=subst(dat[1],w,x),Pt=dat[3],P=dat[2],Q=dat[4],
 fb=liftall(f)*Mod(1,p), fac=factor(fb)[1,1], t='t, modt=subst(liftall(fac),x,t),theta=Mod(t,modt), fp,aux=[],ct=[],M);
 fp=Polrev(vector(7,i,pv(polcoef(f,i-1,x))),x);
 for(i=1,8,theta-=subst(fp,x,theta)/subst(deriv(fp,x),x,theta));
 if(valuation(subst(fp,x,theta),p)<k,error("bad branch lift"));
 my(shift=subst(fp,x,x+theta));
 M=Polrev(vector(6,j,polcoef(shift,7-j,x)),x);
 for(n=0,p-1,
  my(y=subst(fb,x,n));
  if(y!=0 && issquare(y), my(z=[Mod(n,Q),Mod(lift(sqrt(subst(fp,x,n))),Q)],d=toD(z,1,M,theta));aux=concat(aux,[d]);ct=concat(ct,[-polcoef(d[1],0,x)]));
  if(#aux==2,break);
 );
 my(result=vector(3,j,getlog(M,cantor(M,toD(Pt[j],1,M,theta),toD(P,-1,M,theta)),orders[index],aux,ct,theta)));
 my(cu=cuspimages(index,t,modt),
   g0=cantor(M,unramD(cu[1],1,M,theta),toD(P,-1,M,theta)),
   g1=cantor(M,unramD(cu[2],1,M,theta),toD(P,-1,M,theta)),
   nn=orders[index]*(orders[index]+2*(p+1)*[24,12,24,12][index]),
   dd=getlog(M,g0,nn,aux,ct,theta,1)+getlog(M,g1,nn,aux,ct,theta,1));
 my(dl=apply(x->resQ(x),dd));
 if(sum(i=1,2,poldegree(dl[i])>0),error("node divisor log not rational"));
 my(ql=getlog(M,cantor(M,toD(tripimage(index),1,M,theta),toD(P,-1,M,theta)),orders[index],aux,ct,theta));
 [result,liftall(dl),ql]
};
verifylogs()={
alllogs=vector(4,i,atplace(i));
logtable=vector(4,i,alllogs[i][1]);
expected=[[[52,27],[102,165],[135,126]],[[26,129],[0,3],[51,64]],[[60,80],[56,6],[144,113]],[[32,86],[133,45],[80,69]]];
if(logtable!=expected,error("cusp log table mismatch",logtable));
print("PASS cusp log table ",logtable);
node=vector(4,i,alllogs[i][2]); triple=vector(4,i,alllogs[i][3]);
if(node!=[[44,156],[48,117],[151,155],[122,44]] || triple!=[[83,56],[146,156],[116,132],[155,17]],error("H=1 cusp log mismatch"));
print("PASS H=1 log tables ",node," ",triple);
tangent=[[109,71],[93,27],[153,121],[90,2]];
for(i=1,4,for(j=i+1,4,for(k=j+1,4,for(a=1,2,for(b=1,2,for(c=1,2,
  my(u=[i,j,k],v=[a,b,c],M=matrix(6,5,row,col,
   my(l=(row-1)\2+1,vv=(row-1)%2+1,z=u[l]);
   Mod(if(col==1,logtable[z][3][vv],col==2,logtable[z][v[l]][vv],col==3,node[z][vv],col==4,triple[z][vv],tangent[z][vv]),p)));
  if(matrank(M)!=5,error("tangent in known three-place span",[i,j,k,a,b,c]));
))))));
print("PASS any three places give tangent outside rank-four cusp span under every alignment");

};
if(a5exact,read("scripts/signature_3511_a5_hyperell_check.gp"),verifylogs());
