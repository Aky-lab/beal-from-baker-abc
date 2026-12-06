// Exhaustive terminal search for both (3,5,11) direct ghost packets.
// Required input: the exact oriented local residue lists in §6.228.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using I = __int128_t;
using i64 = int64_t;
using U = uint64_t;
static constexpr i64 Xcap = 100000000000000000LL; // strict
static constexpr int Zcap = 55000000;
struct Config {std::string name; int xc,yc,den; std::vector<int> primes;};
int mod(I a,int q){int m=a%q; return m<0?m+q:m;}
int pw(int a,int e,int p){int r=1;for(;e;e>>=1,a=a*a%p)if(e&1)r=r*a%p;return r;}
std::string str(I a){
  if(a<0)return "-"+str(-a);
  if(!a)return "0";
  std::string r; for(;a;a/=10)r.push_back('0'+a%10);
  std::reverse(r.begin(),r.end()); return r;
}
bool prime(int p){if(p<2)return false;for(int a=2;a*a<=p;a++)if(p%a==0)return false;return true;}
struct Filter {
  int q;
  std::vector<int> x5,z11;
  std::vector<bool> cube;
  Filter(int p):q(p),x5(p),z11(p),cube(p){
    for(int a=0;a<q;++a){x5[a]=pw(a,5,q);z11[a]=pw(a,11,q);cube[pw(a,3,q)]=true;}
  }
  bool ok(i64 x,int z)const{return cube[mod(z11[z%q]-x5[mod(x,q)],q)];}
};
struct Prime {
  int q; I weight; std::vector<std::vector<I>> classes;
};
struct Search {
  Config c;
  I P=1;
  std::vector<Prime> ps;
  std::vector<Filter> qcheck;
  U zcount=0,crtcount=0,representatives=0,checkcount=0,units=0;
  explicit Search(Config a,bool rev):c(a){
    if(rev) std::reverse(c.primes.begin(),c.primes.end());
    std::vector<int> listed;
    for(int q:c.primes){
      if(!prime(q)||std::find(listed.begin(),listed.end(),q)!=listed.end()||
        !mod(c.den,q)||!mod(c.xc,q)||!mod(c.yc,q)||(c.xc+c.yc)!=c.den)
         throw std::runtime_error("invalid packet prime/config");
      listed.push_back(q);P*=q;
    }
    for(int q:c.primes){
      Prime a={q,(P/q)*pw(mod(P/q,q),q-2,q),std::vector<std::vector<I>>(q)};
      if(mod(a.weight,q)!=1||a.weight%(P/q)!=0)throw std::runtime_error("bad CRT idempotent");
      const auto inv=pw(mod(c.den,q),q-2,q);
      Filter T(q);
      std::vector<std::vector<int>> root5(q);
      for(int x=1;x<q;++x)root5[T.x5[x]].push_back(x);
      // A zero z mod q is impossible: the oriented certificate retained only
      // the good nonzero t row, not the multiplicative branch q | z.
      for(int z=1;z<q;++z){
        const int xp=mod(I(c.xc)*inv*T.z11[z],q);
        const int yp=mod(I(c.yc)*inv*T.z11[z],q);
        if(T.cube[yp]) for(int r:root5[xp])a.classes[z].push_back((a.weight*r)%P);
      }
      ps.push_back(std::move(a));
    }
    // Necessary cube tests, independent of the oriented Galois computation.
    for(int q=2;q<215;++q)
      if(prime(q)&&q%3==1&&std::find(listed.begin(),listed.end(),q)==listed.end())
        qcheck.emplace_back(q);
    qcheck.emplace_back(9); qcheck.emplace_back(27);
    if(rev)std::reverse(qcheck.begin(),qcheck.end());
  }
  void finish(i64 x,int z){
    ++representatives;
    if(x>=-1&&x<=1)return;
    ++units;
    for(const auto& f:qcheck) if(!f.ok(x,z))return;
    if(std::gcd(x,i64(z))!=1)return;
    ++checkcount;
    std::cout<<"CANDIDATE "<<c.name<<" "<<x<<" "<<z<<"\n";
  }
  // Start at the least representative strictly above -Xcap and add P.
  // C++ integer division rounds toward zero; the explicit remainder handles
  // negative and positive numerators without a signed-floor convention.
  void lift(I a,int z){
    ++crtcount;
    if(a<0||a>=P)throw std::runtime_error("noncanonical CRT residue");
    const I d=-I(Xcap)-a;
    const I k=d/P+(d%P==0);
    for(I x=a+k*P;x<Xcap;x+=P){
      if(x<=-Xcap)throw std::runtime_error("bad signed lift");
      finish(i64(x),z);
    }
  }
  void walk(std::size_t j,I a,int z,const std::vector<const std::vector<I>*>& lists){
    if(j==lists.size()){lift(a,z);return;}
    for(I r:*lists[j]){
      I b=a+r;if(b>=P)b-=P;
      walk(j+1,b,z,lists);
    }
  }
  void run(int zmax){
    std::vector<const std::vector<I>*> lists(ps.size());
    for(int z=2;z<=zmax;++z){
      std::size_t j=0;
      for(;j<ps.size();++j){
         lists[j]=&ps[j].classes[z%ps[j].q]; if(lists[j]->empty())break;
      }
      if(j==ps.size()){++zcount;walk(0,0,z,lists);}
    }
    if(zmax==Zcap) {
      const bool neg=c.name=="-1/8";
      if(zcount!=(neg?14437ULL:24ULL)||crtcount!=(neg?1804625ULL:75000ULL)||
         representatives!=(neg?16087117ULL:5ULL)||checkcount!=0)
        throw std::runtime_error("terminal ledger did not match");
    }
    std::cout<<c.name<<" P="<<str(P)<<" zmax="<<zmax<<" Z="<<zcount
      <<" crt="<<crtcount<<" representatives="<<representatives<<" nonunits="<<units
      <<" cube_filter_and_gcd="<<checkcount<<"\n";
  }
};
int main(int argc,char**argv){
  const int cap=argc>1?std::stoi(argv[1]):Zcap;
  const bool rev=argc>2&&std::string(argv[2])=="reverse";
  if(cap<2||cap>Zcap)return 2;
  for(Config c : {
    Config{"-1/8",1,8,9,{19,41,59,89,151,239,379,401}},
    Config{"9/8",9,-8,1,{19,31,61,71,101,109,139,149,199,239,281}}
  }){
    Search s(c,rev);s.run(cap);
  }
}
