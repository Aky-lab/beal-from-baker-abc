/* Called by BEAL_A5_EXACT_MODEL=1 gp -fq scripts/signature_3511_a5_log.gp. */
V=matrix(4,4,i,j,Mod(localplanes[i][4],Q)^(j-1)); VN=V^-1;
liftvec(v)={
 my(ans=apply(z->bestappr(z,10^145),VN*v~));
 if(sum(i=1,#ans,type(ans[i])!="t_INT"&&type(ans[i])!="t_FRAC"),error("no rational reconstruction"));
 Mod(Polrev(Vec(ans),r),rp)
};
A5j=vector(2,j,sum(l=1,#mons, liftvec(vector(4,i,polcoef(polcoef(localplanes[i][2][j],mons[l][2],w),mons[l][1],H)))*       H^mons[l][1]*w^mons[l][2]));
A=A5j[1]; B=A5j[2];
G=Polrev(vector(7,j,liftvec(vector(4,i,polcoef(localsextics[i][1],j-1,w)))),w);
stored=readvec("research/data/signature-3511-a5-sextics.txt");
assemble(zz)=Polrev(apply(v->Mod(Polrev(v,r),rp),zz),w);
if(G!=assemble(stored[1]),error("canonical sextic mismatch"));
if(poldegree(G,w)!=6 || poldegree(gcd(G,deriv(G,w)),w)!=0,error("singular canonical model"));
if(polcoef(A,8,w)!=0 && polcoef(B,9,w)!=0 && polcoef(A,9,w)==0,print("PASS independent canonical coordinates"),error("basis check"));
rw(a)=divrem(a,Fexact,w)[2];
NN=deriv(Fexact,w)*(A*deriv(B,H)-B*deriv(A,H))-deriv(Fexact,H)*(A*deriv(B,w)-B*deriv(A,w));
N=rw(NN);
VA=vector(7,j,if(j==1,1,0)); VB=VA;
for(i=2,7,VA[i]=rw(VA[i-1]*A);VB[i]=rw(VB[i-1]*B));
if(rw(N^2-sum(i=0,6,polcoef(G,i,w)*VA[7-i]*VB[1+i])),error("wrong characteristic-zero sextic identity"));
print("PASS characteristic-zero hyperelliptic model");

F0=subst(Fexact,H,0);
t0=gcd(F0,deriv(F0,w)); t0/=pollead(t0,w);
t1=gcd(t0,deriv(t0,w)); t1/=pollead(t1,w);
Wc=-polcoef(divrem(F0,(t0/t1)^5,w)[1],0,w);
nfk=nfinit(rp);
lf=select(U->poldegree(U,w)==1,Vec(nffactor(nfk,G2)[,1]));
if(#lf!=1,error("expected one linear factor"));
Wq=-polcoef(lf[1],0,w);
subst2(F,t,v)=subst(subst(F,H,t),w,v);
xC=subst2(B,0,Wc)/subst2(A,0,Wc);
xQ=subst2(B,1,Wq)/subst2(A,1,Wq);
xP=polcoef(polcoef(B,4,w),6,H)/polcoef(polcoef(A,4,w),6,H);
yC=subst2(NN,0,Wc)/subst2(A,0,Wc)^3;
if(subst(G,w,xC)!=yC^2,error("bad cusp C"));
lam=(xQ-xP)/(xQ-xC);
g=sum(i=0,6,polcoef(G,i,w)*(w*xP-lam*xC)^i*(w-lam)^(6-i))/((lam*(xP-xC))^6)*(xC-xP)^6/yC^2;
if(g!=assemble(stored[2]) || polcoef(g,0,w)!=1,error("compact model mismatch"));
print("PASS compact cusp-normalized sextic");

S=read("research/data/signature-3511-a5-sextic-field.txt");
poly=S[1]; rho0=Mod(S[2],poly); th=1620*Mod(S[3],poly);
if(poldegree(poly,w)!=24 || !polisirreducible(poly),error("bad degree-24 root field"));
if(subst(rp,r,rho0)!=0 || sum(i=0,6,subst(liftall(polcoef(G,i,w)),r,rho0)*th^i)!=0,error("root field embedding"));
nf=nfinit(poly);
if(nf.disc!=2^24*3^4*5^12*11^16,error("wrong field discriminant"));
print("PASS certified degree-24 sextic root field and its discriminant");

if(getenv("BEAL_A5_DESCENT")=="1",read("scripts/signature_3511_a5_rank.gp"));
