\\ PARI/GP 2.17.3. Emit complete JSON-lines prime degree tables to stdout.
\\ Example: gp -q this-file.gp | python3 check-beal-3413-poitou-ceiling.py
allocatemem(256*10^6);
J=[-216,-13824,1536];
q=9+3*y+y^2;
t=-4-4*y+5*y^2+3*y^3+y^4;
{for(i=1,#J,
 my(f=q*t^3-J[i]*(y-1), K=nfinit(f), d=Mod((y+2)^2+4,f),
  FL=x^4+5*d*x^2+13*d^2, FM=x^4+10*d*x^2-27*d^2,
  RL=rnfinit(K,FL,1), RM=rnfinit(K,FM,1), L=nfinit(RL), M=nfinit(RM),
  dd=(y+2)^2+4, A=polresultant(f,x^4+5*dd*x^2+13*dd^2,y), C=polresultant(f,x^4+10*dd*x^2-27*dd^2,y),
  dk=2^18*3^14*13^13, dl=2^84*3^60*13^54, dm=2^84*3^58*13^(54+2*(i>1)));
 if(abs(K.disc)!=dk || abs(L.disc)!=dl || abs(M.disc)!=dm || abs(nfdisc(A))!=dl || abs(nfdisc(C))!=dm ||
    poldegree(A)!=56 || poldegree(C)!=56 || polsturm(A)!=0 || polsturm(C)!=4 ||
    abs(idealnorm(K,rnfdisc(K,FL)[1]))*dk^4!=dl ||
    abs(idealnorm(K,rnfdisc(K,FM)[1]))*dk^4!=dm, error("discriminant mismatch"));
 forprime(p=2,5171,
  my(lim=logint(5171,p), k=idealprimedec(K,p,lim), l=idealprimedec(L,p,lim), m=idealprimedec(M,p,lim));
  print([i,p,vector(#k,h,k[h].f),vector(#l,h,l[h].f),vector(#m,h,m[h].f)]);
 ); 
);}
quit
