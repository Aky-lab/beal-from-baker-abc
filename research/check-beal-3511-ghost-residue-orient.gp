default(parisizemax,1000000000);
default(nbthreads,1);
/* Partial trace orientation on the P=0 Kumar--Mukamel family.
   The z=0 and infinity components are handled separately.
   Reject ambiguous affine exceptional points rather than using guesses. */
rmtrace(p,X0,Y0,R)={
 my(al=Mod(R,p), la=(1-al)/2, mu=(1+al)/2, Q=Mod(X0,p), z=x, X=z^p, f=z^6+10*Q*z^3+12*Mod(Y0,p)*z+5*Q^2, m=(p-1)/2,
 aa=8*z^2, bb=-2*(al+1), B0=(2*al-6)*z^3+(2*al+10)*Q,
 C1=2*(al-1)*z,C0=(2*al-2)*z^4+(6*al+10)*Q*z,
 A=aa*X^2+B0*X+C0, B=bb*X+C1,
 N=A^2-f*B^2, D0=aa*mu*z+la*(aa*X+B0), D1=la*bb,
 V0=f*deriv(C1)+deriv(f)*B/2+f^(m+1)*D1,
 V1=deriv(aa)*X^2+deriv(B0)*X+deriv(C0)+f^m*D0,
 J=gcd(N,V0*B-V1*A));
 while(subst(J,x,0)==0,J=J/x);
 if(poldegree(gcd(J,B))>0||poldegree(gcd(J,D0*B-D1*A))>0,return("EXCEPTION"));
 /* affine length plus 1 at (0,-sqrt(5)Q) and two at infinity */
 2*p-poldegree(J)
};

orientation(p,X,Y,S,prod,R)={
 if(X==0,return(-1));
 my(a=rmtrace(p,X,Y,R),b=rmtrace(p,X,Y,-R));
 if(type(a)!="t_STR"&&type(b)!="t_STR"&&a+b!=S,return(-1));
 my(U=if(type(a)!="t_STR",a,if(type(b)!="t_STR",S-b,return(-1))));
 if(5*S^2-(S-2*U)^2!=20*prod,return(-1));
 lift(Mod(5*S+4*(S-2*U),11)/10)
};
{
 F=fileopen("ghost-residues.txt","r");
 q=0;curr=[];good=[[],[]];bad=[0,0];un=vector(2); rr=0;
 while((line=filereadstr(F))!=0,
  my(v=strsplit(line," "),w=apply(eval,v[2..#v]));
  if(v[1]=="P",
   if(q,print([q,good,bad,un]));
   q=w[1];rr=lift(polrootsmod(x^2-5,q)[1]);
   good=[[],[]];un=[0,0];
   n=Mod(q+1,11);
   bad=vector(2,i,my(S=Mod(w[2*i],11),B=Mod(w[2*i+1],11));
       (B==n^2&&(S==2*n||S==-2*n))||(S==0&&B==-n^2));
   curr=[orientation(q,1,2,w[2],w[3],rr),orientation(q,-3,6,w[4],w[5],rr)];,
   my(a=w[2]+1, X=w[3], Y=w[4], z=w[5],u=w[6],S=w[7], t=orientation(q,X,Y,S,w[8],rr));
   if(t==-1||curr[a]==-1,un[a]++);
   if(t==-1||curr[a]==-1||t==curr[a],
     good[a]=setunion(Set(good[a]),[if(z==0,u,-z)]))
  )
 );
 if(q,print([q,good,bad,un]));
 fileclose(F);
}
quit
