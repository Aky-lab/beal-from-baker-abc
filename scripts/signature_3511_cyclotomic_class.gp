/* Unconditional class number certificate for K(zeta_11). */
default(parisizemax,1000000000);
run()={
 my(P=polcompositum(x^2-x-1,polcyclo(11))[1], b=bnfinit(P,1));
 if(poldegree(P)!=20 || b.no!=2 || !bnfcertify(b),error("uncertified class group"));
 print("PASS: class number 2, unconditionally certified");
};
iferr(run(),E,print(E);quit(1));quit(0);
