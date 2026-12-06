// Check the D4 action on the nine points over F3 and the norm of d.
import assert from "node:assert/strict";
const mod=x=>(x+9)%3;
const V=Array.from({length:9},(_,i)=>[i%3,Math.floor(i/3)]);
const key=([a,b])=>a+3*b;
const r=([a,b])=>[mod(-b),a],s=([a,b])=>[a,mod(-b)];
const h=(i,j,x)=>{if(j)x=s(x);while(i--)x=r(x);return x;};
const kind=f=>{const seen=new Set(),lengths=[];for(const x of V){if(seen.has(key(x)))continue;
  let y=x,n=0;do {seen.add(key(y));y=f(y);n++;}while(key(x)!==key(y));lengths.push(n);}
  return lengths.sort((a,b)=>a-b).join(",");};
const checks=["1,1,1,1,1,1,1,1,1","1,4,4","1,2,2,2,2","1,4,4"];
for(let i=0;i<4;i++)for(let j=0;j<2;j++){
  assert.equal(kind(x=>h(i,j,x)),j?"1,1,1,2,2,2":checks[i]);
  const m=j?2:i===0?1:i===2?2:4;
  for(const a of V){
    const g=x=>h(i,j,x).map((u,k)=>mod(u+a[k]));
    let t=[0,0];for(let z=0;z<m;z++)t=g(t);
    const fixed=h(i,j,t);assert.equal(key(t),key(fixed));
    // Zero translation after m iterations means affine conjugacy to h.
    assert.equal(key(t)===0,V.some(x=>key(g(x))===key(x)));
    if(!j&&i!==0)assert.equal(key(t),0);
    if(j&&i%2===1&&key(t)!==0)assert.notEqual(t[0],0);
  }
}
const mul=([a,b],[c,d])=>[a*c-8n*b*d,a*d+b*c-4n*b*d];
const norm=([a,b])=>a*a-4n*a*b+8n*b*b;
const ev=cs=>cs.toReversed().reduce((a,c)=>{const [u,v]=mul(a,[0n,1n]);return [u+c,v];},[0n,0n]);
const q=ev([-4n,-4n,5n,3n,1n]);
const phi=mul(ev([9n,3n,1n]),mul(q,mul(q,q)));
for(const [j,a,b] of [[-216n,6n,10n],[-13824n,12n,10n],[1536n,12n,2n]])
  assert.equal(norm([phi[0]+j,phi[1]-j]),2n**a*3n**b*13n);
console.log("72 affine maps and three exact norms checked");
