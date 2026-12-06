/* Exact upper and lower rank certificates for the genus-two line model. */
default(parisizemax,1000000000);
F6(Z)=16*x^6-(1416+216*Z)*x^4-(6736+3160*Z)*x^3-(2286+17901*Z)*x^2+(26016-38154*Z)*x-56143+25623*Z;
quintic(Z)={
 my(F=F6(Z),r=Z-5);
 if(subst(F,x,r)!=0,error("wrong base point"));
 sum(j=1,6,polcoef(subst(F,x,x+r),j)*x^(6-j))
};
init()={
 my(Z=Mod(z,z^2-z-1), K=nfinit(z^2-z-1), f=quintic(Z), A=pollead(f), Q, e, pol);
 Q=x^4+(752*Z+248)/363*x^3+(1512*Z+1168)/1089*x^2+(-1440*Z-928)/1089*x+(720*Z+464)/9801;
 if(f!=A*(x-(Z+1)/6)*Q,error("incorrect factorization"));
 if(Set(factor(abs(norm(A)))[,1])!=[2,3,11] ||
    Set(factor(abs(norm(poldisc(f))))[,1])!=[2,3,5,11],error("unexpected bad prime"));
 e=rnfequation(K,Q,1); pol=polredabs(e[1],1);
 if(e[3]!=0 || poldegree(e[1])!=8 || !polisirreducible(e[1]),error("wrong embedding offset"));
 my(B=bnfinit(pol[1],1), th=pol[2], ph=subst(lift(e[2]),x,th));
 if(B.no!=1 || !bnfcertify(B),error("class group certificate failed"));
 if(ph^2-ph-1!=0 || sum(j=0,4,subst(lift(polcoef(Q,j)),z,ph)*th^j)!=0,error("wrong embedding"));
 my(ALL=concat(vector(4,i,idealprimedec(B,[2,3,5,11][i]))), units=bnfunits(B,ALL)[1]);
 my(basis=apply(u->nffactorback(B,u),units));
 if(#ALL!=9 || B.sign!=[4,2] || #basis!=15,error("wrong S-unit dimension"));
 [K,B,Z,ph,f,th,(ph+1)/6,basis]
};
upper()={
 my(D=init(),K=D[1],B=D[2],Z=D[3],ph=D[4],f=D[5],th=D[6],rL=D[7],b=D[8],rows=[]);
 my(V=[[2,0,-24,0,1],[2,0,-20,0,1],[2,0,5284,-4932,1],[2,0,-5886,-6094,1],
       [3,0,-142,-4920,3],[3,0,2141,446,3],[5,0,-24,0,1],[5,0,-21,0,1],
       [11,4,-12,0,1],[11,8,-24,0,1],[11,8,-20,0,1],[11,8,-683,-1979,11]]);
 for(i=1,#V,
  my(p=V[i][1],r=V[i][2],a=V[i][3],c=V[i][4],d=V[i][5], pr=idealprimedec(K,p),pp=idealprimedec(B,p));
  if(p==11,
    pr=select(q->idealval(K,Z-r,q)>0,pr);
    pp=select(q->idealval(B,ph-r,q)>0,pp)
  );
  if(#pr!=1 || #pp==0,error("wrong localization",p,r));
  my(u=(a+c*Z)/d, ul=(a+c*ph)/d, v=subst(f,x,u), t=(ul-th)*(ul-rL));
  if(v==0 || t==0 || !if(p==11,nfhilbert(K,v,11,pr[1])==1 && nfhilbert(K,v,2,pr[1])==1,
                          nfislocalpower(K,pr[1],v,2)),error("invalid local point",V[i]));
  my(row=vector(#b,j,Mod(if(prod(h=1,#pp,nfhilbert(B,b[j],t,pp[h]))==1,0,1),2)));
  rows=concat(rows,[row])
 );
 if(matrank(matrix(#rows,#b,i,j,rows[i][j]))!=12,error("rank of local constraints is not twelve"));
 print("PASS: 12 exact local pairing constraints on 15 global classes");
};
remp(a,b)=divrem(a,b)[2];
exq(a,b)={my(v=divrem(a,b)); if(v[2]!=0,error("nonexact Mumford division"));v[1]};
monic(a)=a/pollead(a);
cantor(F,D,E)={
 my(u=D[1],v=D[2],a=E[1],b=E[2],M=gcdext(u,a),N=gcdext(M[3],v+b),dd=N[3],U,V);
 U=monic(exq(u*a,dd^2));
 V=remp(exq(M[1]*N[1]*u*b+M[2]*N[1]*a*v+N[2]*(v*b+F),dd),U);
 while(poldegree(U)>2,U=monic(exq(F-V^2,U)); V=remp(-V,U));
 if(remp(F-V^2,U)!=0,error("invalid Mumford representation"));
 [U,V]
};
mc(F,D,n)={
 my(M=[1,0]);
 while(n>0,if(n%2,M=cantor(F,M,D));n=n\2;if(n>0,D=cantor(F,D,D)));
 M
};
testlower(p,r,N,r2)={
 my(Z=Mod(r,p), f=quintic(Z), A=pollead(f), M=A^4*subst(f,x,x/A));
 if(Z^2-Z-1!=0 || pollead(M)!=1 || poldisc(M)==0,error("bad reduction"));
 my(u=(-16+5*Z)/2, w=(14040-8640*Z)/8, c=Z-5, D=[x,4*A^2], E=[x-A/(u-c), A^2*w/(u-c)^3]);
 if(remp(M-D[2]^2,D[1])!=0 || remp(M-E[2]^2,E[1])!=0,error("bad point"));
 if(N%5 || N%25==0,error("bad group order"));
 my(X=mc(M,D,N/5),Y=mc(M,E,N/5));
 if(poldegree(X[1])==0 || poldegree(mc(M,X,5)[1])!=0 || Y!=mc(M,X,r2),error("wrong 5-projection"));
};
lower()={
 my(Z=Mod(z,z^2-z-1),u=(-16+5*Z)/2,w=(14040-8640*Z)/8);
 if(subst(F6(Z),x,u)!=w^2,error("not a K-point"));
 /* Group orders verified independently by signature_3511_model_torsion.py. */
 testlower(19,15,480,2);
 testlower(79,50,5010,3);
 print("PASS: two rational divisor classes independent in paired mod-5 reductions");
};
iferr(upper();lower(),E,print(E);quit(1));quit(0);
