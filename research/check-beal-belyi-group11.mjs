
const F=[1,0,0,-55,-165,-594,-1100,-2145,-2475,-2970,-1782,-1215], Ds=[55,605];
const mod=(a,q)=>(a%q+q)%q;
const prime=q=>q>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(q))-1)},(_,i)=>i+2).every(t=>q%t);
function trim(a){while(a.length&&a[a.length-1]===0)a.pop();return a;}
function pow(x,n,q){let y=1;for(;n;n>>=1,x=x*x%q)if(n&1)y=y*x%q;return y;}
function polyMul(a,b,q){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=(c[i+j]+a[i]*b[j])%q;return trim(c);}
function rem(a,b,q){let c=a.slice(), inv=pow(b[b.length-1],q-2,q);while(c.length>=b.length){let d=c.length-b.length,h=c[c.length-1]*inv%q;for(let i=0;i<b.length;i++)c[i+d]=mod(c[i+d]-h*b[i],q);trim(c);}return c;}
function gcd(a,b,q){while(b.length){let r=rem(a,b,q);a=b;b=r;}return a;}
function polyPow(a,n,f,q){let r=[1];for(;n;n>>=1,a=rem(polyMul(a,a,q),f,q))if(n&1)r=rem(polyMul(r,a,q),f,q);return r;}
function degrees(a,q){const f=trim(a.map(x=>mod(x,q)));const n=f.length-1;
 const deriv=f.slice(1).map((a,i)=>a*(i+1)%q);
 if(gcd(f,trim(deriv),q).length!==1)throw Error('inseparable polynomial');
 let X=[0,1], counts=Array(n+1).fill(0),out=[];
 for(let i=1;i<=n&&out.reduce((s,j)=>s+j,0)<n;i++){
  X=polyPow(X,q,f,q);
  let u=X.slice();while(u.length<2)u.push(0);u[1]=mod(u[1]-1,q);trim(u);
  let d=gcd(f,u,q).length-1;
  for(let j=1;j<i;j++)if(i%j===0)d-=counts[j]*j;
  if(d%i)throw Error('wrong degrees');
  counts[i]=d/i;
  for(let k=0;k<counts[i];k++)out.push(i);
 }
 if(out.reduce((s,j)=>s+j,0)!==n)throw Error('wrong degree sum');
 return out;
}
function contains(all,K){let A=all.slice();for(const k of K){let i=A.indexOf(k);if(i<0)return false;A.splice(i,1);}return true;}
function binom(degree,a,b){let r=Array(degree+1).fill(0);r[0]=b;r[degree]=a;return r;}

let d=degrees(F.slice(3),2);
if(JSON.stringify(d)!=="[3,5]")throw Error("dyadic critical fiber");
const orders=[...Array(10)].map((_,i)=>i+1).filter(k=>k%2&&pow(3,k,11)===3);
if(JSON.stringify(orders)!=="[1]")throw Error("cyclotomic character exponent");
console.log({dyadicYResidualDegrees:d,forcedCyclotomicExponent:orders[0]});
