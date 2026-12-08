const K=30000n,P=3300n**15n,C=(K**16n-1n)/P;
function root(n,k){let lo=0n,hi=1n;while(hi**k<=n)hi*=2n;while(hi-lo>1n){const m=(hi+lo)>>1n;if(m**k<=n)lo=m;else hi=m}return lo}
const ex=[];for(let i=3;2n**BigInt(i)<=C;i++){let p=true;for(let d=2;d*d<=i;d++)if(i%d===0){p=false;break}if(p||i===4)ex.push(i)}
const M=64*9*7*13,skip=new Set(["3/4/4","3/4/5","3/4/7","3/5/5","4/4/5"]);
const modpow=(a,i)=>{let r=1;while(i--)r=r*a%M;return r};
const tops=Object.fromEntries(ex.map(i=>[i,Number(root(C,BigInt(i)))]));
const powers=new Map(ex.filter(i=>i>3).map(i=>[i,Array.from({length:tops[i]+1},(_,x)=>BigInt(x)**BigInt(i))]));
const res=new Map(ex.filter(i=>i>3).map(i=>[i,Uint32Array.from({length:tops[i]+1},(_,x)=>modpow(x%M,i))]));
let rows=0,pairs=0,checks=0,hits=0,primitive=0;
function g(a,b){while(b)[a,b]=[b,a%b];return a}
for(const i of ex){
 const O=new Uint8Array(M);for(let a=0;a<M;a++)O[modpow(a,i)]=1;
 const ie=BigInt(i);
 for(const j of ex.filter(x=>x>=i))for(const k of ex.filter(x=>x>=j)){
  if((i===3&&j===3)||i===k||skip.has([i,j,k].join("/")))continue;
  const n=tops[j],m=tops[k];if(n<2||m<2||(j===k&&n<3))continue;
  ++rows;pairs+=j===k?(n-1)*(n-2)/2:(n-1)*(m-1);
  const a=res.get(j),b=res.get(k),A=powers.get(j),B=powers.get(k);
  for(let z=2;z<=m;z++)for(let y=2,hi=j===k?z-1:n;y<=hi;y++){
   let rm=a[y]+b[z];if(rm>=M)rm-=M;
   const d=a[y]>=b[z]?a[y]-b[z]:b[z]-a[y];
   const plus=!!O[rm],minus=!!(O[d]||O[d?M-d:0]);
   if(!plus&&!minus)continue;
   if(plus){const x=A[y]+B[z];if(x<=C&&x>=2n){checks++;const t=root(x,ie);if(t>=2n&&t**ie===x){hits++;if(g(y,z)===1)primitive++}}}
   if(minus){const x=A[y]>=B[z]?A[y]-B[z]:B[z]-A[y];if(x>=2n){checks++;const t=root(x,ie);if(t>=2n&&t**ie===x){hits++;if(g(y,z)===1)primitive++}}}
  }
 }
}
console.log({cap:C.toString(),rows,pairs,checks,hits,primitive});
if(rows!==1013||pairs!==66246597||primitive)throw Error('replay did not verify');

