// Exact trace sieve using FNS Lemma 2.3's seven rational curves.
const models = [
 ['27a1',[0,0,1,0,-7]], ['54a1',[1,-1,0,12,8]], ['96a1',[0,1,0,-2,0]],
 ['288a1',[0,0,0,3,0]], ['864a1',[0,0,0,-3,6]], ['864b1',[0,0,0,-24,48]],
 ['864c1',[0,0,0,24,-16]]
];
const dList=[1,-1,2,-2,3,-3,6,-6];
const p=17;
const mod=(a,n)=>(a%n+n)%n;
const primes=Array.from({length:128},(_,i)=>i).filter(q=>q>=5&&q!==p&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(t=>q%t));
const masks=primes.map(q=>{
 const leg=Array(q).fill(-1);leg[0]=0;
 const squares=new Set();
 for(let x=0;x<q;x++){const y=x*x%q;squares.add(y);if(y)leg[y]=1;}
 const L=x=>leg[mod(x,q)];
 function trace([a1,a2,a3,a4,a6]){
   let t=0;
   for(let x=0;x<q;x++)t-=L((a1*x+a3)**2+4*(x*x*x+a2*x*x+a4*x+a6));
   return t;
 }
 // Independently verify the split sign from every allowed singular fiber.
 for(const a of squares)if(a)for(let b=1;b<q;b++)if((a*a+b*b*b)%q===0){
   if(trace([0,0,0,3*b,-2*a])!==L(-3))throw Error('tame split sign');
 }
 const ts=Array.from({length:q},()=>new Set());
 for(const a of squares)for(let b=0;b<q;b++){
  const t=(a*a + b*b*b)%q;
  if(t)ts[t].add(mod(trace([0,0,0,3*b,-2*a]),p));
 }
 // At a tame output prime the Frey cubic has a double root r=a/b.
 // Its split sign is (3r/q)=(-3/q), because a is a nonzero square and b=-r^2.
 ts[0].add(mod(L(-3)*(q+1),p));
 return {q,ts,ref:models.flatMap(([,m])=>dList.map(d=>mod(L(d)*trace(m),p)))};
});
function pow(x,n,q){let y=1;for(;n;n>>=1,x=x*x%q)if(n&1)y=y*x%q;return y;}

const compiled=([1,-1]).map(s=>masks.map(({q,ts,ref})=>{
 const lo=new Uint32Array(q), hi=new Uint32Array(q);
 for(let c=0;c<q;c++){
   const t=mod(s*pow(c,p,q),q);
   for(let i=0;i<56;i++)if(ts[t].has(ref[i])){
     if(i<32)lo[c]|=1<<i;else hi[c]|=1<<(i-32);
   }
 }
 let count=0; for(let c=0;c<q;c++){
   for(let j=0;j<32;j++)count+=(lo[c]>>>j)&1;
   for(let j=0;j<24;j++)count+=(hi[c]>>>j)&1;
 }
 return {q,lo,hi,density:count/q};
}).sort((x,y)=>x.density-y.density));

const bound=2999999999, survivors=new Map();
let nodes=0,terminal=0;
for(let j=0;j<2;j++)for(let i=0;i<56;i++){
 const all=compiled[j].map(({q,lo,hi})=>{
   const arr=i<32?lo:hi,b=1<<(i%32),allowed=Array.from(arr,v=>(v&b)!==0);
   const residues=[];for(let r=0;r<q;r++)if(allowed[r])residues.push(r);
   return {q,allowed,residues};
 }).sort((A,B)=>A.residues.length/A.q-B.residues.length/B.q);
 if(all[0].residues.length===0)continue;
 function walk(r,M,k){
   nodes++;
   if(r>bound)return;
   if(M>bound){
     if(r<2||r%6===0)return;
     terminal++;
     for(let t=k;t<all.length;t++)if(!all[t].allowed[r%all[t].q])return;
     const key=(j===0?1:-1)*r;
     if(!survivors.has(key))survivors.set(key,[]);
     survivors.get(key).push([models[i>>3][0],dList[i%8]]);
     return;
   }
   if(k===all.length)throw Error('not enough distinct CRT primes');
   const {q,residues}=all[k];let inv=1;
   while(M*inv%q!==1)inv++;
   for(const v of residues){
     const x=r+M*mod((v-r%q)*inv,q);
     if(x<=bound)walk(x,M*q,k+1);
   }
 }
 walk(0,1,0);
}
const out=Array.from(survivors,([key,R])=>[Math.abs(key),Math.sign(key),R]).sort((a,b)=>a[1]-b[1]||a[0]-b[0]);

assert(out.length===317,'unexpected CRT survivor count');
const sixth=new Set(Array.from({length:40},(_,i)=>(i+2)**6));
const even3=new Set(Array.from({length:10},(_,i)=>9**(i+1)));
let rows=out.filter(([c,s])=>!sixth.has(c)&&!(s===1&&even3.has(c)));
assert(rows.length===300,'unexpected nonexceptional base count');
function assert(x,reason){if(!x)throw Error(reason);}

const extra=[];
for(let q=131;q<=397;q++){
 if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(t=>q%t===0))continue;
 const leg=Array(q).fill(-1);leg[0]=0;
 const squares=new Set(), cube=new Map();
 for(let x=0;x<q;x++){
   const y=x*x%q; squares.add(y);if(y)leg[y]=1;
   const z=x*x*x%q;if(!cube.has(z))cube.set(z,[]);cube.get(z).push(x);
 }
 const L=x=>leg[mod(x,q)];
 function trace([a1,a2,a3,a4,a6]){
   let t=0;
   for(let x=0;x<q;x++)t-=L((a1*x+a3)**2+4*(x*x*x+a2*x*x+a4*x+a6));
   return t;
 }
 let rewritten=[];
 for(const [c,s,active] of rows){
   const t=mod(s*pow(c,p,q),q), traces=new Set();
   if(t){
     for(const a of squares)for(const b of cube.get(mod(t-a*a,q))??[]){
       traces.add(mod(trace([0,0,0,3*b,-2*a]),p));
     }
   } else traces.add(mod(L(-3)*(q+1),p));
   const rem=active.filter(([f,d])=>traces.has(mod(L(d)*trace(models.find(([k])=>k===f)[1]),p)));
   if(rem.length)rewritten.push([c,s,rem]);else extra.push({c,s,q});
 }
 rows=rewritten;
}

assert(!rows.length&&extra.length===300,'surviving nonexceptional base');
console.log({largestBase:bound,crtNodes:nodes,terminalTests:terminal,preFilter:out.length,extraPrimeExclusions:extra.length,largestNeededPrime:Math.max(...extra.map(x=>x.q))});
