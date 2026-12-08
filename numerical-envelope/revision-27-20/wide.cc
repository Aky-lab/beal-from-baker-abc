#include <algorithm>
#include <gmpxx.h>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using Z=mpz_class; using Bidx=uint64_t;
Z readz(string s){Z a=0;for(char c:s)a=10*a+c-'0';return a;}
Z pw(Z a,int i){Z z=1;while(i--)z*=a;return z;}
Z limited(Z a,int i,Z z){Z t=1;while(i--){if(a&&t>z/a)return z+1;t*=a;}return t;}
int modpow(int a,int i,int m){int z=1;while(i--)z=z*a%m;return z;}
bool exact(Z z,int i){
 if(z<2)return false;
#ifdef BISECT
 Z lo=1, hi=2;
 while(limited(hi,i,z)<z){lo=hi;hi*=2;}
 while(hi-lo>1){Z m=(hi+lo)/2;if(limited(m,i,z)<z)lo=m;else hi=m;}
 return limited(hi,i,z)==z;
#else
 double d=z.get_d();
 Z x(static_cast<uint64_t>(max(1.,i==3?cbrt(d):i==4?sqrt(sqrt(d)):pow(d,1./i))));
 Z y=limited(x,i,z);while(y>z)y=limited(--x,i,z);
 if(y==z)return x>=2;
 while((y=limited(++x,i,z))<z){} return y==z;
#endif
}
struct E {int x,mask;};
struct Sieve {
 int i,j,k,W=1; vector<int> mods;
 vector<vector<vector<E>>> lists;
 vector<vector<int>> testpr;
 unordered_map<int,vector<E>> cache;
 Sieve(int A,int B,int C):i(A),j(B),k(C){
#ifdef BISECT
  mods=i==3?vector<int>{7,9,13,19,37}: i==4?vector<int>{13,17,29}:vector<int>{11,31};
#else
  mods=i==3?vector<int>{9,7,13,19,31}: i==4?vector<int>{16,5,13,17}:vector<int>{11,31};
#endif
  for(int m:mods){
   W*=m;vector<char> ok(m);for(int x=0;x<m;++x)ok[modpow(x,i,m)]=1;
   vector<vector<E>> l(m);for(int b=0;b<m;b++){int v=modpow(b,k,m);for(int a=0;a<m;a++){
    if(gcd(a,m)>1&&gcd(gcd(a,m),b)>1)continue; // a common prime of a,b contradicts primitivity.
    int u=modpow(a,j,m),flag=0;
    if(ok[(u+v)%m])flag|=1;
    if(ok[(u-v+m)%m]||ok[(v-u+m)%m])flag|=2;
    if(flag)l[b].push_back({a,flag});
   }}lists.push_back(move(l));
  }
  for(int m:{63,67,109,127,181,241}){vector<int> ok(m);for(int x=0;x<m;++x)ok[modpow(x,i,m)]=1;testpr.push_back(move(ok));}
 }
 const vector<E>& get(Bidx z){
  int key=static_cast<int>(z%W);auto p=cache.find(key);if(p!=cache.end())return p->second;
  vector<E> old{{0,3}};int w=1;
  for(unsigned j=0;j<mods.size();++j){int m=mods[j],wi=1;while(wi*w%m!=1)++wi;
   vector<E> dst;
   for(auto a:old)for(auto b:lists[j][z%m]){
    int f=a.mask&b.mask;if(!f)continue;
    int q=((b.x-a.x)%m+m)%m;
    dst.push_back({a.x+w*((wi*q)%m),f});
   }
   old.swap(dst);w*=m;
  }
  if(cache.size()>256)cache.clear();
  return cache.emplace(key,move(old)).first->second;
 }
 bool possible(const Z& v){for(const auto &q:testpr)if(!q[mpz_fdiv_ui(v.get_mpz_t(),q.size())])return false;return true;}
};

template<unsigned Q> struct Small {
 array<unsigned,Q> x,y; array<bool,Q> ok{};
 Small(int i,int j,int k){for(unsigned a=0;a<Q;a++){x[a]=modpow(a,j,Q);y[a]=modpow(a,k,Q);ok[modpow(a,i,Q)]=true;}}
 inline unsigned test(Bidx a,Bidx b,unsigned f)const{
   unsigned x0=x[a%Q],y0=y[b%Q],s=x0+y0,d=x0+Q-y0;
   if(s>=Q)s-=Q;
   if(d>=Q)d-=Q;
   if((f&1)&&!ok[s])f^=1;
   if((f&2)&&!ok[d]&&!ok[d?Q-d:0])f^=2;
   return f;
 }
};
int main(int argc,char**argv){
 int shard=argc>1?stoi(argv[1]):0,parts=argc>2?stoi(argv[2]):1;
 assert(shard>=0&&parts>0&&shard<parts);
 int i,j,k;Bidx n,m;string s;long long rows=0;Z hits=0,rep=0;
 while(cin>>i>>j>>k>>s>>n>>m){
  ++rows;Z B=readz(s),rh=0;
  Sieve sieve(i,j,k); Small<37> t37(i,j,k); Small<43> t43(i,j,k); Small<61> t61(i,j,k); Small<73> t73(i,j,k); Small<97> t97(i,j,k); Small<103> t103(i,j,k); Small<109> t109(i,j,k); Small<127> t127(i,j,k); Small<151> t151(i,j,k); Small<163> t163(i,j,k);
  for(Bidx b=2+shard;b<=m;b+=parts){
   Z v=pw(b,k);const auto& wheel=sieve.get(b);
   for(auto e:wheel){
    Bidx lo=e.x>=2?e.x:e.x+sieve.W,maxa=j==k?b-1:n;
    for(Bidx a=lo;a<=maxa;a+=sieve.W){
     unsigned mask=e.mask;
     if(i==3){mask=t43.test(a,b,mask);if(!mask)continue;mask=t61.test(a,b,mask);if(!mask)continue;mask=t73.test(a,b,mask);if(!mask)continue;mask=t97.test(a,b,mask);if(!mask)continue;mask=t103.test(a,b,mask);if(!mask)continue;mask=t109.test(a,b,mask);if(!mask)continue;mask=t127.test(a,b,mask);if(!mask)continue;mask=t151.test(a,b,mask);if(!mask)continue;mask=t163.test(a,b,mask);if(!mask)continue;}
     Z u=pw(a,j);
     bool plus=(mask&1)&&u+v<=B&&sieve.possible(u+v)&&exact(u+v,i);
     Z diff=u>v?u-v:v-u;
     bool minus=(mask&2)&&sieve.possible(diff)&&exact(diff,i);
     if((plus||minus)&&gcd(a,b)==1){cout<<"PRIMITIVE "<<i<<" "<<j<<" "<<k<<" "<<a<<" "<<b<<" "<<plus<<" "<<minus<<endl;return 1;}
     rh+=plus+minus;
    }
   }
  }
  hits+=rh;cout<<"row "<<i<<" "<<j<<" "<<k<<" no primitive hits; "<<rh.get_ui()<<" nonprimitive"<<endl;
 }
 cout<<"COMPLETE "<<rows<<" rows; "<<hits.get_ui()<<" filtered nonprimitive hits; 0 primitive hits"<<endl;
}
