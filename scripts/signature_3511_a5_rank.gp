/* Called after the exact hyperelliptic model check. The analytic
   S-class bound is a separate rejecting Python replay. */
K=bnfinit(rp,1); L=bnfinit(poly,1);
S0=[2,3,5,11];
KP=apply(p0->idealprimedec(K,p0),S0);
LP=apply(p0->idealprimedec(L,p0),S0);
SK=concat(KP); SL=concat(LP);
if(K.disc!=3025 || apply(PP->vecsort(apply(v->v.f,PP)),KP)!=[[2,2],[2,2],[1,1],[1,1]] || apply(v->v.f,idealprimedec(K,7))!=[2,2],error("base Minkowski-bound data"));
if(vecsort(apply(PP->PP.p^PP.f,SL))!=vecsort(concat([[64,64],[9,9,9,9,9,9,81,81],[25,25,625,625],vector(8,i,11)])),error("analytic S-prime norm data"));
if(#SK!=8 || #SL!=22 || K.sign!=[0,2] || L.sign!=[0,12],error("bad S-unit ranks"));

embed(c)=subst(liftall(c),r,rho0);
delt=Mod(-r^3/64-r^2/8-3*r/16+1/2,rp);
if(#nfroots(K,x^2-delt)!=0 || #nfroots(L,x^2-embed(delt))!=2,error("sextic root field lacks the required quadratic subfield"));

UK=bnfunits(K,SK); UL=bnfunits(L,SL);
gK=apply(u->nfbasistoalg(K,nffactorback(K,u)),UK[1]);
gL=apply(u->nfbasistoalg(L,nffactorback(L,u)),UL[1]);
isSunit(nf,t)={my(P=idealfactor(nf,t)[,1]); !sum(i=1,#P,!setsearch(Set(S0),P[i].p))};
if(#gK!=10 || #gL!=34 || sum(i=1,#gK,!isSunit(K,gK[i]))+sum(i=1,#gL,!isSunit(L,gL[i])),error("invalid S-unit candidates"));

/* Local squareclasses from valuation and residue unit exponents. */
scl(nf,P)={
 my(q=P.p,e=P.e,pi=nfbasistoalg(nf,P[2]),bid=idealstar(nf,idealpow(nf,P,if(q==2,2*e+1,1)),2));
 if(idealval(nf,pi,P)!=1,pi=if(e==1,q,nfbasistoalg(nf,idealappr(nf,P))));
 if(idealval(nf,pi,P)!=1,error("no uniformizer"));
 [pi,bid,select(i->bid.cyc[i]%2==0,vector(#bid.cyc,i,i))]
};
veccl(nf,a,P,d)={
 my(v=idealval(nf,a,P), ex=ideallog(nf,a/d[1]^v,d[2]));
 Col(concat([Mod(v,2)],vector(#d[3],i,Mod(ex[d[3][i]],2))))
};
sclblock(nf,P,U)={
 my(d=scl(nf,P),M=matrix(1+#d[3],#U));
 for(j=1,#U,M[,j]=veccl(nf,U[j],P,d));
 M
};
indep(nf,U)={
 my(M=matrix(0,#U));
 forprime(q=2,3,for(i=1,#idealprimedec(nf,q),M=matconcat([M;sclblock(nf,idealprimedec(nf,q)[i],U)])));
 matrank(M)==#U
};
if(!indep(K,gK) || !indep(L,gL),error("global S-unit squareclass independence"));
print("PASS full bases of the S-unit squareclasses, independent at 2 and 3");

/* Norm L/k in the relative basis 1,th,...,th^5. */
changeB=matrix(24,24,i,j,polcoef(lift(rho0^((j-1)%4)*th^((j-1)\4)),i-1,w))^-1;
normrel(s)={
 my(U=changeB*matrix(24,6,i,j,polcoef(lift(s*th^(j-1)),i-1,w)));
 matdet(matrix(6,6,i,j,Mod(Polrev(vector(4,k,U[4*(i-1)+k,j]),r),rp)))
};
normcols=matrix(#gK,#gL);
prodcoords(U,v)=if(#U==#v,prod(j=1,#U,U[j]^v[j]),error("unrepresented unit"));
for(i=1,#gL,my(u=normrel(gL[i]),c=bnfisunit(K,u,UK));if(prodcoords(gK,c)!=u,error("wrong norm coordinates"));normcols[,i]=c);
normcols*=Mod(1,2);
basecols=matrix(#gL,#gK);
for(i=1,#gK,my(u=embed(gK[i]),c=bnfisunit(L,u,UL));if(prodcoords(gL,c)!=u,error("wrong base coordinates"));basecols[,i]=c);
basecols*=Mod(1,2);
if(matrank(normcols)!=7 || matrank(basecols)!=9 || normcols*basecols!=0*normcols*basecols,error("global norm or base rank"));

/* Kummer evaluations of rational cusp differences in the compact model. */
compx(u)=lam*(u-xC)/(u-xP);
thetac=embed(lam)*(th-embed(xC))/(th-embed(xP));
if(sum(i=0,6,embed(polcoef(g,i,w))*thetac^i),error("compact root image"));
if(#nfroots(K,x^2-polcoef(g,6,w))!=2,error("infinity is not split"));
rt=nfroots(K,t0/t1);
if(#rt!=2,error("fivefold cusp coordinates"));
xs=apply(q->compx(subst2(B,0,q)/subst2(A,0,q)),rt);
na=subst2(deriv(deriv(Fexact,H),H),1,W0exact)/2;
nb=subst2(deriv(deriv(Fexact,H),w),1,W0exact);
nc=subst2(deriv(deriv(Fexact,w),w),1,W0exact)/2;
vv=Mod(x,x^2+nb/nc*x+na/nc);
xx=compx((subst2(deriv(B,H),1,W0exact)+vv*subst2(deriv(B,w),1,W0exact))/(subst2(deriv(A,H),1,W0exact)+vv*subst2(deriv(A,w),1,W0exact)));
cus=[-thetac,embed(xs[1])-thetac,embed(xs[2])-thetac,thetac^2-embed(trace(xx))*thetac+embed(norm(xx)),1-thetac];
if(prod(i=1,#cus,cus[i])==0,error("zero cusp evaluation"));

arows=matrix(0,#gL); dims=[]; ranks=[];
atprime(p0,PK)={
 my(z=embed(nfbasistoalg(K,PK[2])),PP=select(t->idealval(L,z,t)>0,idealprimedec(L,p0)),
     bk=scl(K,PK),bl=apply(embed,concat([bk[1]],apply(i->nfbasistoalg(K,bk[2].gen[i]),bk[3]))),
     cv=concat(bl,cus),loc=matrix(0,#cv),gl=matrix(0,#gL),ds=apply(t->t.e*t.f/(PK.e*PK.f),PP));
 if(vecsum(ds)!=6,error("bad local field decomposition"));
 for(i=1,#PP,loc=matconcat([loc;sclblock(L,PP[i],cv)]);gl=matconcat([gl;sclblock(L,PP[i],gL)]));
 my(bld=matrix(matsize(loc)[1],#bl,i,j,loc[i,j]),
    expect=#PP-1-(sum(i=1,#ds,ds[i]%2)>0)+if(p0==2,2*PK.e*PK.f,0));
 if(matrank(loc)-matrank(bld)!=expect,error("cusps do not span the local image"));
 arows=matconcat([arows;matker(loc~)~*gl]);
 dims=concat(dims,[expect]); ranks=concat(ranks,[matrank(matconcat([normcols;arows]))]);
};
for(i=1,#S0,for(j=1,#KP[i],atprime(S0[i],KP[i][j])));
if(dims!=[4,4,2,2,1,1,2,2] || ranks!=[11,15,17,19,20,21,21,21],error("local matrix rank table"));
if(arows*basecols!=0*arows*basecols,error("local rows do not annihilate global base image"));
print("PASS finite local descent: unit quotient dimension ",34-ranks[#ranks]-matrank(basecols));

fu=5*u^6-12*u^5+10*X*u^3+X^2;
if(poldisc(fu,u)!=9331200000*X^8*(X-1)^2,error("Frey good-reduction discriminant identity"));
print("PASS exact Frey discriminant and all arithmetic rank certificates");
