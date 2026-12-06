// Exact trace sieve using FNS Lemma 2.3's seven rational curves.
const models = [
 ['27a1',[0,0,1,0,-7]], ['54a1',[1,-1,0,12,8]], ['96a1',[0,1,0,-2,0]],
 ['288a1',[0,0,0,3,0]], ['864a1',[0,0,0,-3,6]], ['864b1',[0,0,0,-24,48]],
 ['864c1',[0,0,0,24,-16]]
];
const dList=[1,-1,2,-2,3,-3,6,-6];
const p=19;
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
let out=[];
for(let j=0;j<2;j++){
 const bound=6199999;
 for(let c=2;c<=bound;c++){
   if(c%6===0)continue; // FNS Corollary 3.2 excludes this entire row.
   let lo=-1,hi=0xffffff;
   for(const row of compiled[j]){
     const k=c%row.q;
     lo&=row.lo[k];hi&=row.hi[k];
     if(!(lo|hi))break;
   }
   if(lo|hi){
      let active=[];for(let i=0;i<56;i++)if(i<32?((lo>>>i)&1):((hi>>>(i-32))&1))active.push([models[i>>3][0],dList[i%8]]);
      out.push([c,j===0?1:-1,active]);
   }
 }
}

const values=out.map(([c,s])=>[c,s]);
const sixth=[64,729,4096,262144,531441];
const exceptional=[9,4782969];
if(JSON.stringify(values)!==JSON.stringify([...sixth,...exceptional].sort((a,b)=>a-b).map(c=>[c,1]).concat(sixth.map(c=>[c,-1]))))
 throw Error("unexpected surviving bases");
if(!sixth.every(c=>Array.from({length:13},(_,i)=>(i+2)**6).includes(c))||exceptional[1]!==3**14)
 throw Error("incorrect survivor classification");
console.log({largestBase:6199999,allTamePrimesThrough:127,remaining:out});
