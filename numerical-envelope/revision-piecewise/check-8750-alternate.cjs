// Save this note as replay.js. Usage: node replay.js numerical-envelope-27-20-manifest.tsv
const fs=require('node:fs'), crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2],'utf8').replace(/\r\n/g,'\n');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='37d28846be8ad9719570a8637d23e06ee03c8338edb118ef519389add56de844')throw Error('wrong manifest');
const run=(manifest,K,wmode=0)=>{
const C=7181761481074909451n,Kb=BigInt(K),M=new Map(manifest.trim().split("\n").map(l=>{let [i,j,k,B]=l.split(/\s+/);return [[i,j,k].join(","),BigInt(B)];}));
const ex=new Set(["3,4,4","3,4,5","3,4,7","3,5,5","4,4,5","4,5,5"]);
const gg=(a,b)=>{while(b)[a,b]=[b,a%b];return a}, mx=(a,b)=>a>b?a:b;
function root(n,e){if(n<2n)return n;let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/Number(e)));while(h-l>1n){const m=(h+l)>>1n;if(m**e<=n)l=m;else h=m}return l;}
const maxk=Math.floor(14*315/31);const is=x=>x===4||x%2===1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,x)=>x+2).every(p=>x%p);
const labels=Array.from({length:maxk-2},(_,i)=>i+3).filter(is);
function stat(){return {ori:0,rect:0,n:0,root:0,sp:0,rows:[],hits:[]};}
const st=stat();
const signedpow=(x,k,n)=>{let r=1;for(let i=0;i<k;i++)r=r*x%n;return r;};
function split447(h,B,o){
 let n=Number(root(B,4n)), zmax=Number(root(B,7n));
 if(o===2){
   // Both odd yields valuation of sum exactly 1 and hence cannot be a seventh power.
   // Opposite parity gives a primitive Gaussian seventh power, with the unit absorbed.
   for(let a=-Math.floor(Math.sqrt(zmax));a<=Math.floor(Math.sqrt(zmax));a++)for(let b=-Math.floor(Math.sqrt(zmax));b<=Math.floor(Math.sqrt(zmax));b++){
      let z=a*a+b*b;if(z<2||z>zmax||BigInt(z)**7n<h)continue;st.sp++;
      let A=1n,D=0n,aa=BigInt(a),bb=BigInt(b);for(let r=0;r<7;r++)[A,D]=[A*aa-D*bb,D*aa+A*bb];
      A=A<0n?-A:A;D=D<0n?-D:D;if(A<4n||D<4n)continue;
      let x=root(A,2n),y=root(D,2n);if(x*x===A&&y*y===D&&gg(x,y)===1n)st.hits.push([4,4,7,String(x),String(y),z,"Gaussian"]);
   }return;
 }
 // Difference orientation: distinct parity -> x+y,x-y own seventh powers;
 // both odd -> u=(x+y)/2, v=(x-y)/2, one 16 times a seventh power and the other a seventh power.
 for(let scale of [0,1,2])for(let a=1;scale===1?16n*BigInt(a)**7n<=BigInt(n):BigInt(a)**7n<=2n*BigInt(n);a++)for(let b=1;scale===2?16n*BigInt(b)**7n<=BigInt(n):BigInt(b)**7n<=2n*BigInt(n);b++){
    let u=BigInt(a)**7n*(scale===1?16n:1n),v=BigInt(b)**7n*(scale===2?16n:1n);
    if(u<=v||scale===0&&(u+v)%2n||scale!==0&&(u+v)%2n===0n)continue;
    let x=scale===0?(u+v)/2n:u+v,y=scale===0?(u-v)/2n:u-v;
    if(x>BigInt(n)||y<2n||x**4n<h||gg(x,y)!==1n)continue;st.sp++;
    let d=x**4n-y**4n,z=root(d,7n);
    if(z>=2n&&z**7n===d)st.hits.push([4,4,7,String(x),String(y),String(z),"factor"]);
 }
}
for(const i of labels)for(const j of labels.filter(x=>x>=i))for(const k of labels.filter(x=>x>=j)){
 const tag=[i,j,k].join(",");if(i===k||i===3&&j===3||ex.has(tag))continue;
 const L=i*j/gg(i,j)*k/gg(i*j/gg(i,j),k), A=L/i+L/j+L/k,d=3*L-4*A;
 const h=mx(mx(C,M.get(tag)??0n)+1n,2n**BigInt(k));
 if((h.toString(2).length-1)*d>=14*3*L)continue;
 for(let o=0;o<3;o++){
  const sig=[i,j,k];if(o&&sig[o]===sig[o-1])continue;
  const [u,v]=sig.filter((_,t)=>t!==o);
  const ba=4*L/u,bb=4*L/v;
  const S=Kb**BigInt(3*L)*BigInt(v)**BigInt(ba)*BigInt(u)**BigInt(bb)/BigInt(u+v)**BigInt(ba+bb);
  if(h**BigInt(d)>S)continue;
  const B=root(S,BigInt(d));st.ori++;st.rows.push([tag,o,String(h),String(B)]);
  if(tag==="4,4,7"){split447(h,B,o);continue;}
  const ihe=BigInt(i),je=BigInt(j),ke=BigInt(k), min=2n**ihe, loz=o===2?mx(2n,root(h-1n,ke)+1n):2n,hiz=root(B,ke);
  if(hiz>4_000_000n)throw Error("z range");
  const mods=i===3?(wmode?[7,9,19,31,37]:[7,9,13,19,37]):i===4?[16,5,13,17]:[11,31];
  const rest=wmode?[43,61,73,97,103,109,127,151,157,163,181]:[43,61,67,73,97,103,109,127,151,157];
  const tables=[...mods,...rest].map(q=>{
    const yes=new Uint8Array(q);for(let a=0;a<q;a++)yes[signedpow(a,i,q)]=1;
    return Array.from({length:q},(_,b)=>{let rhs=signedpow(b,k,q);return Uint8Array.from({length:q},(_,a)=>{
      let lhs=signedpow(a,j,q);return yes[(o===0?lhs+rhs:o===1?lhs-rhs+q:rhs-lhs+q)%q];});});
  });
  const wheelCache=new Map();
  for(let z=Number(loz);z<=Number(hiz);z++){
    const Z=BigInt(z)**ke, low=o===0?mx(2n**je,h-Z):o===1?mx(h,Z+min):2n**je, high=o===0?B-Z:o===1?B:Z-min;
    if(high<low)continue;
    const an=Number(root(low-1n,je)+1n), mxn=Number(root(high,je));
    if(an>mxn)continue;st.rect+=mxn-an+1;
    let totalW=mods.reduce((a,b)=>a*b,1), key=z%totalW;
    let ys=wheelCache.get(key);
    if(!ys){
     let w=1;ys=[0];
     for(let qidx=0;qidx<mods.length;qidx++){
       let q=mods[qidx],yy=[],wi=1;
       while(wi*w%q!==1)wi++;
       const allowed=[];const mask=tables[qidx][z%q];for(let s=0;s<q;s++)if(mask[s]&&!(gg(s,q)>1&&gg(gg(s,q),z)>1))allowed.push(s);
       for(const y of ys)for(const s of allowed)yy.push(y+w*((wi*((s-y)%q+q))%q));
       ys=yy;w*=q;
     }
     if(wheelCache.size>100)wheelCache.clear();
     wheelCache.set(key,ys);
    }
    const back=rest.map((q,id)=>[q,tables[mods.length+id][z%q]]);
    for(const y0 of ys){
      for(let y=y0+totalW*Math.ceil((an-y0)/totalW);y<=mxn;y+=totalW){
        st.n++;
        let ok=true;for(const [q,mask] of back)if(!mask[y%q]){ok=false;break;}
        if(!ok||gg(y,z)!==1)continue;
        const Y=BigInt(y)**je,w=o===0?Y+Z:o===1?Y-Z:Z-Y;
        if(w<min)continue;st.root++;
        if(root(w,ihe)**ihe===w)st.hits.push([i,j,k,y,z,o]);
      }
    }
  }
 }
}
return st;};
const five=(K,manifest)=>{
const C=7181761481074909451n, label=[4,5,5], d=3*20-4*(5+4+4), h=BigInt(manifest.split("\n").find(x=>x.startsWith("4 5 5 ")).split(/\s+/)[3])+1n;
function ir(n,e){if(n<2n)return n;let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/Number(e)));while(h-l>1n){let m=(l+h)>>1n;if(m**e<=n)l=m;else h=m}return l}
const g=(a,b)=>{while(b)[a,b]=[b,a%b];return a}
const sp=(a,e,n)=>{let r=1;while(e--)r=r*a%n;return r};
let log=[];
for(let o=0;o<2;o++){
 const u=label.filter((_,t)=>t!==o)[0],v=label.filter((_,t)=>t!==o)[1];
 const I=BigInt(80/u),J=BigInt(80/v);
 const B=ir(BigInt(K)**60n*BigInt(v)**I*BigInt(u)**J/BigInt(u+v)**(I+J),BigInt(d));
 if(B<h)continue;
 const n=Number(ir(B,5n)), hs=[];
 for(let a=1;BigInt(a)**4n<=BigInt((o===0?2:1)*n);a++){
   for(let m of [1n,125n]){
    const s=m*BigInt(a)**4n;if(s<=BigInt((o===0?2:1)*n))hs.push(Number(s));}
 }
 const mods=[16,5,13,17,29,37,41,53,61,73].map(q=>{
  let good=new Uint8Array(q);for(let x=0;x<q;x++)good[sp(x,4,q)]=1;
  return [q,good,Uint8Array.from({length:q},(_,x)=>sp(x,5,q))];
 });
 let pairs=0, checks=0, hits=[];
 const pw=Array.from({length:n+1},(_,x)=>BigInt(x)**5n);
 for(const s of hs){
  let low=o===0?Math.max(2,s-n):s+2,high=o===0?Math.min(n,Math.floor(s/2)):n;
  for(let x=low;x<=high;x++){
    let y=o===0?s-x:x-s;pairs++;
    let ok=true;for(const [q,good,v] of mods)if(!good[(o===0?v[x%q]+v[y%q]:v[x%q]-v[y%q]+q)%q]){ok=false;break}
    if(!ok||g(x,y)!==1)continue;
    let T=o===0?pw[x]+pw[y]:pw[x]-pw[y],c=o===0?T:pw[x];
    if(c<h||c>B||T<16n)continue;checks++;
    if(ir(T,4n)**4n===T)hits.push([x,y,o]);
  }
 }
 log.push({o,n,B:String(B),hs:hs.length,pairs,checks,hits});
}return log;};
for(let wheel=0;wheel<2;wheel++){const v=run(raw,8750,wheel);if(v.hits.length||v.ori!==45||v.rect!==19462188356||v.sp!==3579)throw Error(JSON.stringify(v));console.log(v);}
const a=five(8750,raw);if(a.length!==2||a.some(v=>v.hits.length))throw Error(JSON.stringify(a));console.log(a);

