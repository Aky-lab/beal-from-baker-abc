// Exact coefficient checks for the local field profiles in §6.223.
// Coefficients in Z[t]/(t^2+t-1) are used at the unramified quadratic place.
import assert from "node:assert/strict";
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c-b*d];
const product=(a,b)=>{const u=Array(a.length+b.length-1).fill(0n);
  for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)u[i+j]+=a[i]*b[j]; return u;};
const bin=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r;};
const mod=(a,p)=>(a%p+p)%p;
const val=(x,p)=>{if(!x)return Infinity;let n=0;while(x%p===0n){x/=p;n++;}return n;};
const q=[-4n,-4n,5n,3n,1n];
const phi=product([9n,3n,1n],product(q,product(q,q)));
const pow=(f,n)=>{let r=[1n];while(n--)r=product(r,f);return r;};
const coeff=(g,t,k)=>{
  let w=[1n,0n],a=[0n,0n];
  for(let i=k;i<g.length;i++){a=add(a,w.map(x=>x*g[i]*bin(i,k)));w=mul(w,t);}
  return a;
};
const vals=(g,t,p)=>g.map((_,k)=>Math.min(...coeff(g,t,k).map(a=>val(a,p))));
const firstEdge=(ys,n,h)=>{
  assert.equal(ys[0],h); assert.equal(ys[n],0);
  for(let i=1;i<n;i++)assert(ys[i]*n>=h*(n-i));
};
const rows=[[-216n,1n],[-13824n,4n],[1536n,11n]];
for(const [j,r] of rows){
  const g=phi.slice();g[0]+=j;g[1]-=j;
  assert.deepEqual(g.map(x=>mod(x,3n)),
    product(product(pow([0n,1n],2),pow([1n,1n],6)),pow([2n,1n,1n],3)).map(x=>mod(x,3n)));
  const tame=j===-216n;
  const mod13=pow([-r,1n],tame?14:13);
  assert.deepEqual(g.map(x=>mod(x,13n)),(tame?mod13:product([-1n,1n],mod13)).map(x=>mod(x,13n)));
  firstEdge(vals(g,[r,0n],13n),tame?14:13,1);
  firstEdge(vals(g,[j===1536n?0n:12n,0n],3n),2,j===1536n?1:5);
  firstEdge(vals(g,[-1n,0n],3n),6,j===1536n?1:5);
  firstEdge(vals(g,j===1536n?[0n,1n]:[6n,7n],3n),3,j===1536n?1:5);
}
console.log("Three exact Newton polygons at 3 and one at 13 for each comparator");
