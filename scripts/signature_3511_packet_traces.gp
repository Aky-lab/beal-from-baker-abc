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
run(p)={
 my(R=lift(polrootsmod(x^2-5,p)[1]), Zs=[[1,0],[1,2],[-3,6]]);
 for(k=1,#Zs,
   my(X=Zs[k][1],Y=Zs[k][2],Q=Mod(X,p),F=x^6+10*Q*x^3+12*Mod(Y,p)*x+5*Q^2);
   if(poldisc(F)==0,next);
   my(S=p+1-(2+sum(i=0,p-1,1+kronecker(lift(subst(F,x,i)),p))),
       A=rmtrace(p,X,Y,R),B=rmtrace(p,X,Y,-R),U);
   if(type(A)!="t_STR" && type(B)!="t_STR" && A+B!=S,error("mismatched Frobenius sum"));
   U=if(type(A)!="t_STR",A,if(type(B)!="t_STR",S-B,error("both orientations exceptional")));
   print([p,k,R,S,U]);
 );
};
runall()={
 my(v=[19,29,31,41,59,61,71,79,89,101,109,131,139,149,151]);
 for(j=1,#v,run(v[j]))
};
iferr(runall(),E,print(E);quit(1));quit(0);
