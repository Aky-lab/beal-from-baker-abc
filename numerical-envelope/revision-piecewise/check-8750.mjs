function generate8750(manifest,K=8750n){
 const known=new Map(manifest.trim().split("\n").map(line=>{
   const [a,b,c,h]=line.trim().split(/\s+/);return [a+','+b+','+c,BigInt(h)];
 }));
 const C=7181761481074909451n;
 const gcd=(a,b)=>{while(b){const s=b;b=a%b;a=s;}return a;};
 const lcm=(a,b)=>a/gcd(a,b)*b;
 const bits=n=>n.toString(2).length-1;
 function root(x,k){let lo=0n,hi=1n<<BigInt(1+Math.floor(bits(x)/Number(k)));while(lo+1n<hi){const m=(lo+hi)>>1n;if(m**k<=x)lo=m;else hi=m;}return lo;}
 const omit=['3,4,4','3,4,5','3,4,7','3,5,5','4,4,5'];
 const maxLabel=Number((42n*105n-1n)/31n);
 const P=Array.from({length:maxLabel-2},(_,i)=>i+3).filter(n=>n===4||
  Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d!==0));
 let checked=0,minB=null,maxXY=0n;
 const R=[];
 for(let q=0;q<P.length;q++)for(let v=q;v<P.length;v++)for(let w=v;w<P.length;w++){
   const j=[P[q],P[v],P[w]],id=j.join(',');
   if(q===w||j[0]===3&&j[1]===3||omit.includes(id))continue;
   const e=j.map(BigInt),L=e.reduce(lcm),s=e.map(t=>L/t).reduce((a,b)=>a+b),D=3n*L-4n*s;
   if(105n*s>71n*L)throw Error('reciprocal sum');
   checked++;
   const c1=C>(known.get(id)||0n)?C:known.get(id);
   const a0=(1n<<e[2]),lo=c1+1n>a0?c1+1n:a0;
   if(BigInt(bits(lo))*D>=42n*L)continue;
   const Kfix=K**(3n*L),bcut=lo**D;
   for(let i=0;i<3;i++){
     if(i&&j[i]===j[i-1])continue;
     const [a,b]=e.filter((_,k)=>k!==i),m=4n*L/a,n=4n*L/b;
     const num=Kfix*b**m*a**n,den=(a+b)**(m+n);
     if(num<bcut*den)continue;
     const hi=root(num/den,D);
     if(hi**D*den>num||(hi+1n)**D*den<=num)throw Error('bad bound');
     const xy=e.map(t=>root(hi,t));
     maxXY=xy.reduce((z,x)=>x>z?x:z,maxXY);
     R.push({j,i,lo:String(lo),hi:String(hi),xy:xy.map(String)});
   }
 }
 return {checked,maxLabel,active:R.length,maxXY:String(maxXY),rows:R};
}function independent8750(data) {
 const gcd=(a,b)=>{while(b){const s=b;b=a%b;a=s;}return a;};
 function root(x,n){
   if(x<2n)return x;let u=1n<<BigInt(1+Math.floor((x.toString(2).length-1)/Number(n)));
   while(true){const v=((n-1n)*u+x/u**(n-1n))/n;if(v>=u)return u;u=v;}
 }
 const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
 const rmod=(x,m)=>(x%m+m)%m;
 function modpow(a,n,m){let v=1;for(;n;n>>=1,a=a*a%m)if(n&1)v=v*a%m;return v;}
 function safe(n){const k=Number(n);if(!Number.isSafeInteger(k))throw Error('unsafe base');return k;}
 const out=[];
 for(const R of data.rows){
   const [i,j,k]=R.j,ori=R.i,lo=BigInt(R.lo),hi=BigInt(R.hi);
   if(i===4&&j===5&&k===5)continue;
   const I=BigInt(i),J=BigInt(j),K=BigInt(k),xMin=2n**I,yMin=2n**J;
   const core=i===3?[7,9,13,19,31]:i===4?[16,5,17,29]:[11,31,41];
   const trail=[37,43,61,73,97,103,109,127,151,157,181,193].filter(q=>!core.includes(q));
   const builds=core.map((q,id)=>{
     const q0=core.slice(0,id).reduce((a,b)=>a*b,1);
     const inv=Array.from({length:q-1},(_,x)=>x+1).find(x=>(x*q0)%q===1);
     return {q,q0,inv};
   });
   const modulus=core.reduce((a,b)=>a*b,1);
   const sy=ori===2?-1:1,sz=ori===1?-1:1;
   const make=q=>{
     const x=new Uint8Array(q),y=new Uint16Array(q),z=new Uint16Array(q);
     for(let v=0;v<q;v++){x[modpow(v,i,q)]=1;y[v]=modpow(v,j,q);z[v]=modpow(v,k,q);}
     return Array.from({length:q},(_,v)=>Uint8Array.from({length:q},(_,u)=>
        x[rmod(sy*y[u]+sz*z[v],q)]&&gcd(gcd(u,q),v)===1?1:0));
   };
   const masks=core.map(make),tail=trail.map(make),wheel=new Map();
   let scanned=0,roots=0,box=0,hits=[];
   const z0=ori===2?max(2n,root(lo-1n,K)+1n):2n;
   for(let z=safe(z0);z<=safe(root(hi,K));z++){
     const S=BigInt(z)**K;
     const L=ori===0?max(yMin,lo-S):ori===1?max(lo,S+xMin):yMin;
     const H=ori===0?hi-S:ori===1?hi:S-xMin;
     if(L>H)continue;
     const a0=safe(root(L-1n,J)+1n),a1=safe(root(H,J));
     if(a0>a1)continue;box+=a1-a0+1;
     const key=z%modulus;
     let vals=wheel.get(key);
     if(vals===undefined){
       vals=[0];
       for(let m=0;m<builds.length;m++){
         const {q,q0,inv}=builds[m],mask=masks[m][z%q],v=[];
         const allow=Array.from({length:q},(_,j)=>j).filter(j=>mask[j]);
         for(const b of allow)for(const y of vals)v.push(y+q0*rmod((b-y)*inv,q));
         vals=v;
       }
       if(wheel.size>80)wheel.clear();
       wheel.set(key,vals);
     }
     const row=trail.map((q,i)=>[q,tail[i][z%q]]);
     for(let r of vals){
       const first=a0+rmod(r-a0,modulus);
       for(let y=first;y<=a1;y+=modulus){
         scanned++;
         let ok=true;for(const [q,mask] of row)if(!mask[y%q]){ok=false;break;}
         if(!ok||gcd(y,z)!==1)continue;
         const T=BigInt(sy)*BigInt(y)**J+BigInt(sz)*S;
         if(T<xMin)throw Error('box did not enforce positivity');
         roots++;const x=root(T,I);if(x**I===T)hits.push([String(x),y,z]);
       }
     }
   }
   out.push({id:R.j.join(','),ori,box,scanned,roots,hits});
 }
 return out;
}
function independent455(data) {
 const gcd=(a,b)=>{while(b){const s=b;b=a%b;a=s;}return a;};
 const root4=x=>{let u=1n<<BigInt(1+Math.floor((x.toString(2).length-1)/4));while(true){const v=(3n*u+x/(u*u*u))/4n;if(v>=u)return u;u=v;}};
 const rows=[];
 for(const R of data.rows.filter(r=>r.j.join(',')==='4,5,5')){
   const n=Number(R.xy[2]), sum=R.i===0, lo=BigInt(R.lo),hi=BigInt(R.hi);
   const fields=[16,5,17,29,41,97,113,137,193].map(q=>{
     const allowed=new Uint8Array(q), t=new Uint8Array(q);
     for(let x=0;x<q;x++){let xx=x*x%q;allowed[xx*xx%q]=1;t[x]=xx*xx%q*x%q;}
     return {q,allowed,t};
   });
   const H=[];
   for(let v=1;v**4<=(sum?2*n:n);v++){
     H.push(v**4); if(125*v**4<=(sum?2*n:n))H.push(125*v**4);
   }
   let pairs=0,exact=0,hits=[];
   for(const h of H){
     const y0=sum?Math.max(2,h-n):2, y1=sum?Math.floor(h/2):n-h;
     for(let y=y0;y<=y1;y++){
       const z=sum?h-y:h+y;
       pairs++;
       if(!fields.every(({q,allowed,t})=>allowed[(t[z%q]+(sum?t[y%q]:q-t[y%q]))%q]))continue;
       if(gcd(y,z)>1)continue;
       const Y=BigInt(y)**5n,Z=BigInt(z)**5n,X=Z+(sum?Y:-Y),C=sum?X:Z;
       if(C<lo||C>hi||X<16n)continue;
       exact++;const x=root4(X);
       if(x**4n===X)hits.push([String(x),y,z]);
     }
   }
   rows.push({ori:R.i,pairs,exact,hits,n});
 }
 return rows;
}
import fs from 'node:fs';
import crypto from 'node:crypto';
import assert from 'node:assert/strict';
const raw=fs.readFileSync(process.argv[2],'utf8').replace(/\r\n/g,'\n');
assert.equal(crypto.createHash('sha256').update(raw).digest('hex'),
             '37d28846be8ad9719570a8637d23e06ee03c8338edb118ef519389add56de844');
const data=generate8750(raw);
assert.equal(data.checked,7068);
assert.equal(data.maxLabel,142);
assert.equal(data.active,47);
console.log(JSON.stringify({type:"orientation table",...data}));
const extra=independent8750(data);
assert.equal(extra.length,45);
assert(extra.every(x=>x.hits.length===0));
assert.equal(extra.reduce((n,r)=>n+r.box,0),38720975906);
assert.equal(extra.reduce((n,r)=>n+r.scanned,0),265509771);
assert.equal(extra.reduce((n,r)=>n+r.roots,0),369);
console.log(JSON.stringify({type:"general incremental replay",rows:extra}));
const small=independent455(data);
assert.deepEqual(small.map(x=>x.pairs),[2428692,11375903]);
assert(small.every(x=>x.hits.length===0));
assert.deepEqual(small.map(x=>x.exact),[25,111]);
console.log(JSON.stringify({type:"linear-factor replay",rows:small}));

