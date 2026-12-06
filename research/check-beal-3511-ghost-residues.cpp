
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <numeric>
using namespace std;
int mod(long long a,int p){int r=a%p;return r<0?r+p:r;}
int pw(int a,int e,int p){int z=1;for(;e;e>>=1,a=mod(1LL*a*a,p))if(e&1)z=mod(1LL*a*z,p);return z;}
int main(int argc,char**argv){
 assert(argc==2);for(int p=19;p<=atoi(argv[1]);p++)if(p%5==1||p%5==4){
   bool prime=true;for(int u=2;u*u<=p;u++)if(p%u==0){prime=false;break;}if(!prime)continue;
   int d=2;while(pw(d,(p-1)/2,p)!=p-1)d++;
   vector<int> sq(p*p,-1),q1(p,-1);q1[0]=0;sq[0]=0;
   for(int a=0;a<p;a++)for(int b=0;b<p;b++){int s=mod(1LL*a*a+1LL*d*b*b,p)+p*mod(2LL*a*b,p);if(s)sq[s]=1;if(!b&&a)q1[s]=1;}
   const int Q=p*p;
   vector<int> a1(Q),b1(Q),a3(Q),b3(Q),a6(Q),b6(Q);
   for(int i=0;i<Q;i++){int a=i%p,b=i/p;
     int a2=mod(1LL*a*a+1LL*d*b*b,p),b2=mod(2LL*a*b,p);
     a1[i]=a;b1[i]=b;
     a3[i]=mod(1LL*a2*a+1LL*d*b2*b,p);b3[i]=mod(1LL*a2*b+1LL*b2*a,p);
     a6[i]=mod(1LL*a3[i]*a3[i]+1LL*d*b3[i]*b3[i],p);b6[i]=mod(2LL*a3[i]*b3[i],p);
   }
   auto t1=[&](int X,int Y){int j=mod(10LL*X,p),k=mod(12LL*Y,p),l=mod(5LL*X*X,p),z=-1;
     for(int i=0;i<p;i++)z-=q1[mod(a6[i]+j*a3[i]+k*a1[i]+l,p)];return z;};
   auto t2=[&](int X,int Y){int j=mod(10LL*X,p),k=mod(12LL*Y,p),l=mod(5LL*X*X,p),z=-1;
     for(int i=0;i<Q;i++)z-=sq[mod(a6[i]+j*a3[i]+k*a1[i]+l,p)+p*mod(b6[i]+j*b3[i]+k*b1[i],p)];return z;};
   int gx[]={1,mod(-3,p)},gy[]={2,6},gs[2],gt[2];
   for(int k=0;k<2;k++){gs[k]=t1(gx[k],gy[k]);gt[k]=((gs[k]*gs[k]-t2(gx[k],gy[k]))/2)-2*p;}
   printf("P %d %d %d %d %d\n",p,gs[0],gt[0],gs[1],gt[1]);
   auto test=[&](int X,int Y,int row,int w){
     int a=t1(X,Y),r=mod(a,11);
     if(r!=mod(gs[0],11)&&r!=mod(gs[1],11))return;
     int b=(a*a-t2(X,Y))/2-2*p;
     for(int k=0;k<2;k++)if(r==mod(gs[k],11)&&mod(b,11)==mod(gt[k],11))
        printf("C %d %d %d %d %d %d %d %d\n",p,k,X,Y,row,w,a,b);
   };
   for(int w=1;w<p;w++)if(w!=p-1)test(pw(w,2,p),pw(w,3,p),0,w);
   for(int a=1;a<p;a++){test(0,a,1,0);test(a,0,2,0);}
   fflush(stdout);
 }
}
