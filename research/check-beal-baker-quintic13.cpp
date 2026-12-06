// Signed finite sieve for A^3+B^5=s*C^13 below the certified Baker height.
// Use only integer residue operations. The Python verifier checks the base caps
// and exact real-integer cube tests on all output survivors.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
#include <omp.h>
using U = uint64_t;
using Mask = uint32_t;
constexpr U BMAX=15848931924ULL;
constexpr int CMAX=8376;
constexpr std::array<int,7> wheel={9,7,13,19,31,37,43};
constexpr U M=767484081ULL;
constexpr std::array<int,17> extra={61,67,73,79,97,103,109,127,139,151,157,163,181,193,199,211,223};
constexpr int bits=1+BMAX/M;
static_assert(bits==21);
int mod(U x,int q){return int(x%q);}
int powmod(int x,int a,int q){U y=1;for(int i=0;i<a;i++)y=y*x%q;return int(y);}
struct PrimeRows{
 int q=0;
 std::vector<std::vector<unsigned char>> ok;
 std::vector<std::vector<Mask>> word;
};
PrimeRows init(int q,bool fast){
 PrimeRows out;out.q=q;out.ok.resize(q,std::vector<unsigned char>(q));
 std::vector<unsigned char> cube(q);
 for(int a=0;a<q;a++)cube[powmod(a,3,q)]=1;
 for(int u=0;u<q;u++)for(int b=0;b<q;b++){
   const int y=powmod(b,5,q);
   // u=0 means C divisible by q (or by 3 when q=9), never B=0 mod q.
   out.ok[u][b]=cube[(u-y+q)%q]&&(u!=0||b!=0);
 }
 if(fast){
   out.word.resize(q,std::vector<Mask>(q));
   for(int u=0;u<q;u++)for(int r=0;r<q;r++)for(int t=0;t<bits;t++)
     if(out.ok[u][(r+t*(M%q))%q])out.word[u][r]|=Mask(1)<<t;
 }
 return out;
}
int target(int C,int s,int q){ return (s*powmod(C%q,13,q)+q)%q; }
Mask explicit_word(const std::vector<unsigned char>& ok,int q,int r){
 Mask ans=0;for(int t=0;t<bits;t++)if(ok[(r+t*(M%q))%q])ans|=Mask(1)<<t;
 return ans;
}
struct Record{int C=0,s=0;U nodes=0,passes=0;std::vector<U> survivors;};
int main(int argc,char**argv){
 int start=argc>1?std::atoi(argv[1]):2,end=argc>2?std::atoi(argv[2]):CMAX;
 U limit=argc>3?std::stoull(argv[3]):BMAX;
 if(limit<2||limit>BMAX)throw std::invalid_argument("B limit");
 if(start<2||end>CMAX||start>end)throw std::invalid_argument("base interval");
 std::array<PrimeRows,wheel.size()> W;std::array<PrimeRows,extra.size()> E;
 U product=1;
 for(int i=0;i<int(wheel.size());i++){W[i]=init(wheel[i],false);product*=wheel[i];}
 if(product!=M)throw std::logic_error("wrong wheel");
 for(int i=0;i<int(extra.size());i++){
   const int q=extra[i];
   E[i]=init(q,true);
   for(int u=0;u<q;u+=7)for(int r=0;r<q;r+=5)
      if(E[i].word[u][r]!=explicit_word(E[i].ok[u],q,r))throw std::logic_error("bad word");
 }
 // A known nonprimitive solution is a control for the homogeneous relation.
 // The coprimality rule is allowed to reject this tuple, so use power testing
 // alone for the identity check (the exact Python verifier also checks it).
 for(const auto& row:E){int q=row.q,b=powmod(2,18,q),c=128%q,a=powmod(2,30,q);
   if((powmod(a,3,q)+powmod(b,5,q)-powmod(c,13,q)+q)%q)throw std::logic_error("control");
 }
 std::vector<Record> records(2*(end-start+1));
 #pragma omp parallel for schedule(dynamic,8)
 for(int id=0;id<int(records.size());id++){
   Record rec;int C=start+id/2,s=id%2?1:-1;rec.C=C;rec.s=s;
   std::array<const Mask*,extra.size()> tab;
   for(int j=0;j<int(extra.size());j++)tab[j]=E[j].word[target(C,s,extra[j])].data();
   std::vector<unsigned> R(1,0),N;
   U step=1;
   for(int level=0;level<int(wheel.size())-1;level++){
     int q=wheel[level],u=target(C,s,q);
     std::vector<std::vector<unsigned>> offsets(q);
     for(int r=0;r<q;r++)for(int t=0;t<q;t++)
       if(W[level].ok[u][(r+t*(step%q))%q])offsets[r].push_back(unsigned(step*t));
     N.clear();
     for(unsigned r:R)for(unsigned d:offsets[r%q])N.push_back(r+d);
     R.swap(N);step*=q;
     if(R.empty())break;
   }
   if(R.empty()){records[id]=std::move(rec);continue;}
   const int last=wheel.back(),u=target(C,s,last);
   if(step*last!=M)std::abort();
   std::array<std::vector<unsigned>,43> off;
   for(int r=0;r<last;r++)for(int t=0;t<last;t++)
     if(W.back().ok[u][(r+t*(step%last))%last])off[r].push_back(unsigned(step*t));
   for(unsigned low:R)for(unsigned d:off[low%43]){
      unsigned r=low+d;rec.nodes++;
      Mask x=tab[0][r%61]&tab[1][r%67]&tab[2][r%73];
      if(!x)continue;
      x&=tab[3][r%79]&tab[4][r%97]&tab[5][r%103]&tab[6][r%109];
      if(!x)continue;
      x&=tab[7][r%127]&tab[8][r%139]&tab[9][r%151]&tab[10][r%157];
      if(!x)continue;
      x&=tab[11][r%163]&tab[12][r%181]&tab[13][r%193]&tab[14][r%199]&tab[15][r%211]&tab[16][r%223];
      while(x){
         unsigned t=__builtin_ctz(x);x&=x-1;
         U B=U(r)+M*t;
         if(B<2||B>limit||std::gcd(B,U(C))!=1)continue;
         rec.passes++;rec.survivors.push_back(B);
      }
   }
   records[id]=std::move(rec);
 }
 U nodes=0,passes=0;
 for(const auto&r:records){
   nodes+=r.nodes;passes+=r.passes;
   for(U B:r.survivors)std::cout<<"candidate "<<r.C<<' '<<r.s<<' '<<B<<'\n';
 }
 std::cout<<"summary "<<start<<' '<<end<<' '<<records.size()<<' '<<nodes<<' '<<passes<<'\n';
}
