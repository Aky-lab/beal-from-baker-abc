// Independent full enumeration: sorted exact powers, no modular filters.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using U=__uint128_t;
U power(U a,unsigned e){U z=1;while(e--)z*=a;return z;}
int main(){
 const std::vector<unsigned> e={3,4,5,7,11,13,17,19,23,29,31,37,41};
 uint64_t rows=0,pairs=0,imprimitive=0,primitive=0;
 for(unsigned a:e)for(unsigned b:e)for(unsigned c:e){
  if(a>b||b>c||((a==3&&b==3)||(a==4&&b==4)||(a==3&&b==4&&(c==4||c==5||c==7))||(a==3&&b==5&&c==5)))continue;
  const unsigned den=4*a*b*c-5*(a*b+b*c+a*c);
  const unsigned h=(40*a*b*c+den-1)/den;
  assert(h<=65);
  U cap=U(1)<<h;
  if((U(1)<<c)>cap)continue;
  ++rows;
  std::vector<U> A,B,C;
  for(uint64_t u=2;power(u,a)<=cap;++u)A.push_back(power(u,a));
  for(uint64_t u=2;power(u,b)<=cap;++u)B.push_back(power(u,b));
  for(uint64_t u=2;power(u,c)<=cap;++u)C.push_back(power(u,c));
  for(uint64_t i=0;i<B.size();++i)for(uint64_t j=0;j<C.size();++j){
    ++pairs; U s=B[i]+C[j], d=B[i]>=C[j]?B[i]-C[j]:C[j]-B[i];
    for(U v:{s,d})if(std::binary_search(A.begin(),A.end(),v)){
       if(std::gcd(i+2,j+2)==1)++primitive; else ++imprimitive;
    }
  }
 }
 std::cout<<rows<<" "<<pairs<<" "<<imprimitive<<" "<<primitive<<"\n";
 return !(rows==85&&pairs==12552511&&imprimitive==30&&primitive==0);
}
