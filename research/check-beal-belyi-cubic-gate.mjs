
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
function check(q){
 let types={good:[],a:[],b:[],c:[]};
 const squares=new Set(Array.from({length:q-1},(_,i)=>pow(i+1,3,q)));
 const fifth=new Set(Array.from({length:q-1},(_,i)=>pow(i+1,5,q)));
 const zpow=new Set(Array.from({length:q-1},(_,i)=>pow(i+1,11,q)));
 for(let eta=2;eta<q;eta++)if([...zpow].some(z=>fifth.has(z*eta%q)&&squares.has(mod(z*(1-eta),q)))){
   let f=F.slice();f[0]-=eta;types.good.push([eta,degrees(f,q)]);
 }
 const f8=F.slice(3);
 for(let u=1;u<q;u++){
   let a=Array(11).fill(0);a[0]=3*u*u;a[5]=-11*u;a[10]=33;
   types.a.push([u,[1,...degrees(a,q)]]);
   types.b.push([u,[...degrees(f8,q),...degrees(binom(3,-55,u),q)]]);
   types.c.push([u,degrees(binom(11,-1215,-u),q)]);
 }
 return Ds.map(D=>{const K=degrees(binom(3,1,-D),q);
 let counts=Object.entries(types).map(([key,A])=>[key,A.filter(([,L])=>contains(L,K)).length,A.length]);
 let wit=Object.entries(types).map(([key,A])=>[key,A.filter(([,L])=>contains(L,K)).map(([u])=>u)]);
 return {q,D,K,counts,wit};});
}

const [row7]=check(7), [,row31]=check(31);
if(JSON.stringify(row7.counts)!==JSON.stringify([["good",0,5],["a",0,6],["b",2,6],["c",0,6]]))
 throw Error("the 55 field at 7");
if(JSON.stringify(row31.counts)!==JSON.stringify([["good",0,29],["a",12,30],["b",10,30],["c",0,30]]))
 throw Error("the 605 field at 31");
const D8=3n**5n*5n**6n*11n**7n;
if(D8!==73990352390625n)throw Error("octic discriminant");
console.log({row7,row31,octicDiscriminant:D8.toString()});
