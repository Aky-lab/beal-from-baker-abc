// Observational local filter only: all residue reductions, not solution height.
#include <algorithm>
#include <cassert>
#include <cstring>
#include <numeric>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
using ll=long long;
int mod(ll a,int p){int r=a%p;return r<0?r+p:r;}
int powm(ll a,int j,int p){int b=1;while(j){if(j&1)b=b*a%p;a=a*a%p;j>>=1;}return b;}
struct F{int a,b;};
F mul(F x,F y,int p,int d){return {mod(1LL*x.a*y.a+1LL*d*x.b*y.b,p),mod(1LL*x.a*y.b+1LL*x.b*y.a,p)};}
int main(int argc,const char **argv){
 const bool profiles=argc==2 && std::strcmp(argv[1],"--profiles")==0;
 assert(argc==1 || profiles);
 int p; while(std::cin>>p){
  assert(p>5 && p!=11);
  for(int i=2;i*i<=p;++i)assert(p%i);
  int d=2;while(powm(d,(p-1)/2,p)!=p-1)++d;
  bool split=powm(5,(p-1)/2,p)==1;
  std::vector<int> s1(p),s2(p*p), sixth(p*p),u3(p*p),uu(p*p);
  for(int j=0;j<p*p;++j){
   F t{j%p,j/p},t2=mul(t,t,p,d),t3=mul(t,t2,p,d),t6=mul(t3,t3,p,d);
   s2[t2.a+p*t2.b]++;
   uu[j]=j;u3[j]=t3.a+p*t3.b;sixth[j]=t6.a+p*t6.b;
   if(t.b==0)s1[t2.a]++;
  }
  std::set<int> powers;for(int z=0;z<p;++z)powers.insert(powm(z,11,p));
  std::map<int,std::pair<int,int>> rep;
  int rejected_pairs=0;
  for(int X=0;X<p;++X)for(int Y=0;Y<p;++Y){
   if(!X&&!Y)continue;
   int uz=(powm(X,5,p)+powm(Y,3,p))%p;
   if(!powers.count(uz))continue;
   if(uz==0)continue;
   int key;
   if(X&&Y) key=mod(-powm(X,5,p)*powm(powm(Y,3,p),p-2,p),p);
   else if(!X) key=p+powm(Y,(p-1)/std::gcd(5,p-1),p);
   else key=2*p+powm(X,(p-1)/std::gcd(3,p-1),p);
   const auto [row, inserted] = rep.emplace(key,std::make_pair(X,Y));
   if(!inserted){
     const auto [a,b]=row->second;
     if(X&&Y){
       const int ax=mod(1LL*X*powm(a,p-2,p),p);
       const int by=mod(1LL*Y*powm(b,p-2,p),p);
       const int v=mod(1LL*ax*ax*powm(by,p-2,p),p);
       assert(powm(v,3,p)==ax&&powm(v,5,p)==by);
     }else{
       bool matched=false;
       for(int v=1;v<p;++v)
         if(mod(1LL*a*powm(v,3,p),p)==X&&mod(1LL*b*powm(v,5,p),p)==Y){
           matched=true;break;
         }
       assert(matched);
     }
   }
  }
  std::set<std::pair<int,int>> pairs;
  ll q=split?p:p*p;
  int phi=0;
  if(split){while(mod(phi*phi-phi-1,p)!=0)++phi;}
  int nodalSign=split?(powm(mod(3*(phi+2),p),(p-1)/2,p)==1?1:-1):-1;
  int nodal=mod(nodalSign*(q+1),11);
  pairs.insert({nodal,nodal}); // v at t=1: node branches in K(sqrt(3(phi+2))).
  for(auto [key,XY]:rep){
   auto [X,Y]=XY;
   int n1=2,n2=2;
   for(int j=0;j<p*p;++j){
    ll a=mod(1LL*(sixth[j]%p)+10LL*X*(u3[j]%p)+12LL*Y*(uu[j]%p)+5LL*X*X,p);
    ll b=mod(1LL*(sixth[j]/p)+10LL*X*(u3[j]/p)+12LL*Y*(uu[j]/p),p);
    n2+=s2[a+p*b];
    if(j<p)n1+=s1[a];
   }
   ll t1=p+1-n1,t2=1LL*p*p+1-n2;
   assert((t1*t1-t2)%2==0);
   ll a2=(t1*t1-t2)/2;
   ll t3=t1*t2-a2*t1+3LL*p*t1;
   ll t4=t1*t3-a2*t2+1LL*p*t1*t1-4LL*p*p;
   if(!split&&t1!=0){std::cerr<<"nonzero inert trace";return 1;}
   ll A=split?t1:t2;
   assert((A*A-(split?t2:t4))%2==0);
   ll B=(A*A-(split?t2:t4))/2-2*q;
   if(profiles)std::cout<<"PROFILE "<<p<<" "<<X<<" "<<Y<<" "<<A<<" "<<B<<"\n";
   int k=0;
   for(int r=0;r<11;++r)if(mod(r*r-A*r+B,11)==0){
      int v=mod(A-r,11);
      if(!split && v!=r){std::cerr<<"inert trace mismatch "<<p;return 1;}
      pairs.insert({r,v});++k;
   }
   if(!k)++rejected_pairs; // split coefficient prime cannot realize irreducible trace polynomial
  }
  std::cout<<p<<" "<<rep.size()<<" "<<rejected_pairs;
  for(auto [a,b]:pairs)std::cout<<" "<<a<<","<<b;
  std::cout<<"\n";
 }
}
