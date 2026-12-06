// Exact trace sieve using FNS Lemma 2.3's seven rational curves.
const models = [
 ['27a1',[0,0,1,0,-7]], ['54a1',[1,-1,0,12,8]], ['96a1',[0,1,0,-2,0]],
 ['288a1',[0,0,0,3,0]], ['864a1',[0,0,0,-3,6]], ['864b1',[0,0,0,-24,48]],
 ['864c1',[0,0,0,24,-16]]
];
const dList=[1,-1,2,-2,3,-3,6,-6];

const mod=(a,n)=>(a%n+n)%n;
const isprime=q=>q>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(q))-1)},(_,i)=>i+2).every(t=>q%t);
const primes=Array.from({length:128},(_,i)=>i).filter(q=>q>=5&&isprime(q));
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
 const ts=Array.from({length:q},()=>new Set());
 for(const a of squares)for(let b=0;b<q;b++){
  const t=(a*a + b*b*b)%q;
  if(t)ts[t].add(trace([0,0,0,3*b,-2*a]));
 }
 ts[0].add(L(-3)*(q+1));
 return {q,ts,ref:models.flatMap(([,m])=>dList.map(d=>L(d)*trace(m)))};
});
function pow(x,n,q){let y=1;for(;n;n>>=1,x=x*x%q)if(n&1)y=y*x%q;return y;}
const cap=13442n**23n;
const remain=[];let tests=0,signatures=0;
const sixth=new Set(Array.from({length:20},(_,i)=>(i+2)**6));
const even3=new Set(Array.from({length:10},(_,i)=>9**(i+1)));
for(let p=29;(2n**BigInt(p))<cap;p++)if(isprime(p)){
 signatures++;
 for(let c=2;BigInt(c)**BigInt(p)<cap;c++){
   if(c%6===0||sixth.has(c))continue;
   for(const s of [-1,1]){
     if(s===1&&even3.has(c))continue;
     tests++;
     let active=Array.from({length:56},(_,i)=>i);
     for(const {q,ts,ref} of masks){
       if(q===p)continue;
       const t=mod(s*pow(c,p,q),q);
       const valid=new Set(Array.from(ts[t],t=>mod(t,p)));
       active=active.filter(i=>valid.has(mod(ref[i],p)));
       if(!active.length)break;
     }
     if(active.length)remain.push([p,c,s,active.map(i=>[models[i>>3][0],dList[i%8]])]);
   }
 }
}

if(remain.length||tests!==6992||signatures!==56)throw Error("unexpected large exponent census");
console.log({remaining:remain.length,signedBases:tests,exponents:signatures});
