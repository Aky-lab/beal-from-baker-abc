// Exact trace sieve using FNS Lemma 2.3's seven rational curves.
const models = [
 ['27a1',[0,0,1,0,-7]], ['54a1',[1,-1,0,12,8]], ['96a1',[0,1,0,-2,0]],
 ['288a1',[0,0,0,3,0]], ['864a1',[0,0,0,-3,6]], ['864b1',[0,0,0,-24,48]],
 ['864c1',[0,0,0,24,-16]]
];
const dList=[1,-1,2,-2,3,-3,6,-6];
const p=23;
const mod=(a,n)=>(a%n+n)%n;
const primes=Array.from({length:98},(_,i)=>i).filter(q=>q>=5&&q!==p&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(t=>q%t));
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
const out=[];
for(let c=2;c<=9875;c++)for(const s of [-1,1]){
 let active=Array.from({length:56},(_,i)=>i);
 for(const {q,ts,ref} of masks){
   const t=mod(s*pow(c,p,q),q);
   active=active.filter(i=>ts[t].has(ref[i]));
   if(!active.length)break;
 }
 if(active.length)out.push([c,s,active.map(i=>[models[i>>3][0],dList[i%8]])]);
}

const values=out.map(([c,s])=>[c,s]);
const expected=[64,729,4096].flatMap(c=>[-1,1].map(s=>[c,s]));
if(JSON.stringify(values)!==JSON.stringify(expected))throw Error("unexpected surviving bases");
if(![2,3,4].every(n=>expected.some(([c])=>c===n**6)))
 throw Error("not all surviving bases are sixth powers");
console.log({signedBasesTested:2*(9875-1),primes:masks.length,remaining:out});
