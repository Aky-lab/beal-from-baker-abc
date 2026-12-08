#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <numeric>
#include <chrono>
using namespace std;
using Z=__uint128_t;
Z parse(string s){Z t=0;for(char c:s)t=10*t+c-'0';return t;}
Z pw(Z x,int i){Z t=1;while(i--)t*=x;return t;}
bool power(Z z,int i){if(z<2)return false; double w=i==3?cbrt((double)z):(i==4?sqrt(sqrt((double)z)):pow((double)z,1.0/i));Z a=w; if(a<1)a=1;
 // Exact floor-root check; the estimate only sets a starting point.
 while(pw(a,i)>z)--a;
 while(pw(a+1,i)<=z)++a;
 return a>1&&pw(a,i)==z;
}
int main(){ int i,j,k,n,m;string s;long long pairs=0,hits=0,primitive=0,rows=0; constexpr unsigned mod=4095;
while(cin>>i>>j>>k>>s>>n>>m){if(n<2||m<2||(j==k&&n==2))continue; ++rows;
 Z B=parse(s); vector<Z> y(n+1),z(m+1); vector<unsigned> yr(n+1),zr(m+1); vector<bool> ok(mod);
for(int a=0;a<mod;++a){unsigned v=1;for(int e=0;e<i;++e)v=v*a%mod;ok[v]=true;}
for(int a=2;a<=n;++a){y[a]=pw(a,j);yr[a]=y[a]%mod;}
for(int b=2;b<=m;++b){z[b]=pw(b,k);zr[b]=z[b]%mod;}
for(int b=2;b<=m;++b)for(int a=2;a<=(j==k?b-1:n);++a){++pairs;
 unsigned sum=yr[a]+zr[b];if(sum>=mod)sum-=mod;
 if(ok[sum] && y[a]+z[b]<=B && power(y[a]+z[b],i)){++hits;primitive+=gcd(a,b)==1;}
 unsigned d=y[a]>=z[b]?yr[a]+mod-zr[b]:zr[b]+mod-yr[a];if(d>=mod)d-=mod;
 if(ok[d]&&power(y[a]>=z[b]?y[a]-z[b]:z[b]-y[a],i)){++hits;primitive+=gcd(a,b)==1;}
 }
}
cout<<rows<<" "<<pairs<<" "<<hits<<" "<<primitive<<endl;
}