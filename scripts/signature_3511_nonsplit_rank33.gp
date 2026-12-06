/* Exact rank upper bound for the 33-twist of the line model. */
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

rowF(B,pp,b,t)=vector(#b,i,Mod(if(prod(j=1,#pp,nfhilbert(B,b[i],t,pp[j]))==1,0,1),2));
run()={
 my(D=init(),K=D[1],B=D[2],Z=D[3],ph=D[4],f=D[5],th=D[6],rL=D[7],b=D[8],rows=[]);
 my(V=[[2,0,-24,0,1],[2,0,-20,0,1],[2,0,5284,-4932,1],[2,0,-5886,-6094,1],
       [3,0,7475,380,3],[3,0,4307,-2938,3],[5,0,3761,2641,1],[5,0,8041,4306,1],
       [11,4,649,-3776,1],[11,8,6548,488,1],[11,8,1774,-260,121]]);
 for(i=1,#V,
  my(p=V[i][1],r=V[i][2],a=V[i][3],c=V[i][4],d=V[i][5],pr=idealprimedec(K,p),pp=idealprimedec(B,p));
  if(p==11,
    pr=select(q->idealval(K,Z-r,q)>0,pr);
    pp=select(q->idealval(B,ph-r,q)>0,pp)
  );
  if(#pr!=1 || #pp==0,error("wrong localization"));
  my(u=(a+c*Z)/d, ul=(a+c*ph)/d, v=33*subst(f,x,u), t=(ul-th)*(ul-rL));
  if(v==0 || t==0 ||
    !if(p==11,nfhilbert(K,v,11,pr[1])==1 && nfhilbert(K,v,2,pr[1])==1,
       nfislocalpower(K,pr[1],v,2)), error("invalid local point",V[i]));
  rows=concat(rows,[rowF(B,pp,b,t)])
 );
 my(W=w^4+18*w^2+61, E=nfinit(W), p2=idealprimedec(E,2), h=Mod(w,W),
    phiE=-(h^2+7)/4, alpha=3+56*phiE+(-61-10*phiE)*h,
    fE=Polrev(vector(6,j,subst(lift(polcoef(f,j-1,x)),z,phiE))),
    ar=3+56*ph, br=-61-10*ph, c0=-7-4*ph,
    t=((ar-th)^2-br^2*c0)*((ar-rL)^2-br^2*c0));
 if(phiE^2-phiE-1!=0 || #p2!=1 || p2[1].e*p2[1].f!=4 ||
    !nfislocalpower(E,p2[1],33*subst(fE,x,alpha),2),error("invalid quadratic local point"));
 rows=concat(rows,[rowF(B,idealprimedec(B,2),b,t)]);
 if(matrank(matrix(#rows,#b,i,j,rows[i][j]))!=12,error("wrong upper rank"));
 print("PASS: 12 exact pairing rows, so the quadratic twist has rank at most 2");
};
iferr(run(),E,print(E);quit(1));quit(0);
