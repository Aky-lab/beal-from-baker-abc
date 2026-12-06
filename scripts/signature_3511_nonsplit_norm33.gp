/* Norm-index replay for J over K(sqrt(33)); run the two rank replays separately. */
F6(a)=16*x^6-(1416+216*a)*x^4-(6736+3160*a)*x^3-(2286+17901*a)*x^2+(26016-38154*a)*x-56143+25623*a;
vp(p,a)=vector(poldegree(a)+1,i,valuation(polcoef(a,i-1),p));
sqbit(a,p)={my(v=valuation(a,p)); [v%2,if(kronecker(lift(a/p^v)%p,p)==1,0,1)]};
simple(F,p,a,n)={
 my(v=vecmin(vp(p,F)), G=F/p^v, c=a, d=lift(Mod(1,p)*lift(subst(deriv(G),x,a))));
 if(d==0 || valuation(subst(G,x,a),p)<1,error("not a simple root",a));
 for(k=1,n-1,
  my(q=subst(G,x,c)/p^k);
  if(valuation(q,p)<0,error("wrong Hensel iterate"));
  c+=p^k*lift(Mod(-lift(q),p)/Mod(d,p))
 ); c+O(p^n)
};
run()={
 my(Z=Mod(z,z^2-z-1),K=nfinit(z^2-z-1),F=F6(Z),c=Z-5,r=(Z+1)/6,A=57834*Z-93798,G,Q);
 G=F/((x-c)*(x-7+5*Z));
 if(type(G)!="t_POL",error("not a quartic"));
 Q=x^4+(752*Z+248)/363*x^3+(1512*Z+1168)/1089*x^2+(-1440*Z-928)/1089*x+(720*Z+464)/9801;
 if(sum(j=1,6,polcoef(subst(F,x,x+c),j)*x^(6-j))!=A*(x-r)*Q,error("quintic mismatch"));
 my(g3=subst(G,x,1+Z+3*x)/81,H3=a^2-a-1,z3=ffgen(Mod(1,3)*H3,'a),g5=Mod(1,5)*subst(lift(G),z,3));
 if(vector(5,i,Mod(1,3)*subst(lift(polcoef(g3,i-1)),z,z3)) != [1+2*z3,2+z3,2,2,1],error("wrong quartic at 3"));
 if(factorff(sum(j=0,4,Mod(1,3)*subst(lift(polcoef(g3,j)),z,z3)*x^j),3,H3)[,2] != [1,1]~ ||
    vecsort(apply(poldegree,factormod(sum(j=0,4,Mod(1,3)*subst(lift(polcoef(g3,j)),z,z3)*x^j),z3)[,1]))!=[1,3]~,error("wrong factors at 3"));
 if(g5!=(x-2)*(x^3+2*x^2+4*x+2) || !polisirreducible(Mod(1,5)*(x^3+2*x^2+4*x+2)),error("wrong factors at 5"));
 my(z4,z8);
 /* Compute these roots at high precision; the first digit selects the branch. */
 z4=select(t->lift(t)%11==4,polrootspadic(z^2-z-1,11,15))[1];
 z8=select(t->lift(t)%11==8,polrootspadic(z^2-z-1,11,15))[1];
 if(vp(11,subst(subst(lift(G),z,z4),x,9+x))!=[1,2,1,1,0] ||
    vp(11,subst(subst(lift(G),z,z8),x,9+x))!=[2,1,1,0,0],error("wrong Newton polygons at 11"));
 my(q8=subst(lift(Q),z,z8),L=simple(subst(q8,x,x/121),11,2,8)/121);
 my(S=2+11*simple(subst(q8,x,2+11*x),11,10,8));
 if(lift(121*L)%11^4!=13983 || lift(S)%11^3!=233,error("wrong Hensel branches"));
 my(t8=[6548+488*z8,(1774-260*z8)/121,(z8+1)/6],A8=57834*z8-93798);
 my(bits=matrix(3,3,i,j,0));
 for(i=1,3,my(b=sqbit(33*A8*(t8[i]-L),11),d=sqbit(33*A8*(t8[i]-S),11));bits[i,1]=b[1];bits[i,2]=d[1];bits[i,3]=d[2]);
 if(bits!=[1,1,1;0,1,1;1,1,0] || matrank(Mod(1,2)*bits)!=3,error("missing independent twist witness"));
 my(forms=[[3,0, [(-142-4920*Z)/3,(2141+446*Z)/3],[(7475+380*Z)/3,(4307-2938*Z)/3],[1,1;0,0]],
           [5,0,[-24,-21],[3761+2641*Z,8041+4306*Z],[0,0;1,1]],
           [11,4,[-12],[649-3776*Z],Mat(0)],
           [11,8,[-24,-20,(-683-1979*Z)/11],[6548+488*Z,(1774-260*Z)/121,r],[1,0,1;0,0,1;0,0,0]]]);
 my(dims=vector(#forms));
 for(i=1,#forms,my(d=forms[i],pr=idealprimedec(K,d[1]));
  if(d[1]==11,pr=select(t->idealval(K,Z-d[2],t)>0,pr));
  if(#pr!=1,error("wrong prime"));
  my(m=matrix(#d[3],#d[4],j,k,(1-nfhilbert(K,33,A*(d[3][j]-d[4][k]),pr[1]))/2));
  if(m!=d[5],error("wrong cross pairing",d[1],d[2],m));
  dims[i]=matrank(Mod(1,2)*m)
 );
 if(dims!=[1,1,0,2],error("wrong norm-index parity"));
 if(!nfislocalpower(K,idealprimedec(K,2)[1],33,2),error("dyadic extension not split"));
 print("PASS: norm-index dimensions [1,1,0,2]; even quadratic 2-infinity Selmer corank");
};
iferr(run(),E,print(E);quit(1));quit(0);
