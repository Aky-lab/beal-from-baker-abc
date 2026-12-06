import assert from "node:assert/strict";
function count(bits, polynomial, row){
 const size=1<<bits;
 const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&size)a^=polynomial;}return r;};
 let n=2; // monic degree-three coefficient of the y-term gives two points at infinity
 for(let x=0;x<size;x++){
   const h=mul(mul(x,x),x)^(row===0?1:0), f=row===0?1:x;
   for(let y=0;y<size;y++)if((mul(y,y)^mul(h,y))===f)n++;
 }return n;
}
const counts=[];
for(let row=0;row<2;row++){
 const n4=count(2,7,row),n16=count(4,19,row),A=5-n4,B=(A*A-(17-n16))/2;
 counts.push([n4,n16,A,B-8]);
}
assert.deepEqual(counts,[[7,31,-2,1],[5,33,0,0]]);
// Split auxiliary primes for all four possible quadratic semisimplifications.
function local(q){
 const mod=x=>((x%q)+q)%q;
 const pow=(a,n)=>{let r=1;while(n){if(n%2)r=mod(r*a);a=mod(a*a);n=Math.floor(n/2);}return r;};
 const quad=Array(q).fill(-1);quad[0]=0;for(let i=1;i<q;i++)quad[mod(i*i)]=1;
 const d=quad.indexOf(-1);
 const mul=(a,b)=>{const a0=a%q,a1=(a/q)|0,b0=b%q,b1=(b/q)|0;
  return mod(a0*b0+d*a1*b1)+q*mod(a0*b1+a1*b0);};
 const Q=q*q,quad2=Array(Q).fill(-1);quad2[0]=0;for(let a=1;a<Q;a++)quad2[mul(a,a)]=1;
 const A=Array.from({length:Q},(_,x)=>{const x3=mul(mul(x,x),x),x6=mul(x3,x3);return [x%q,(x/q)|0,x3%q,(x3/q)|0,x6%q,(x6/q)|0];});
 const mod11=x=>((x%11)+11)%11;
 const sg=(q%5===1?1:-1), c3=quad[mod(-3)];
 const target=[1,c3,sg,sg*c3].map(sign=>{const h=mod11(sign*(q+1));return [h,h];});
 for(let u=0;u<Q;u++){const a=u%q,b=(u/q)|0;assert.equal(quad2[u],quad[mod(a*a-d*b*b)]);}
 let tested=0;
 const ok=target.map(()=>new Set()),tuples=target.map(()=>[]), check=(x,y,row)=>{
  tested++;
  let A1=-1;// q+1-#C(Fq), two points at infinity from monic degree six.
  const c=mod(5*x*x),j=mod(10*x),k=mod(12*y);
  for(let r=0;r<q;r++){const [a,b,g,h,i,l]=A[r];A1-=quad[mod(i+j*g+k*a+c)];}
  const which=target.map(([v,w])=>mod11(v+w-A1)===0);
  if(!which.some(Boolean))return;
  let A2=-1;
  for(const [a,b,g,h,i,l] of A)A2-=quad2[mod(i+j*g+k*a+c)+q*mod(l+j*h+k*b)];
  const B=(A1*A1-A2)/2;
  for(let i=0;i<target.length;i++)if(which[i]&&mod11(B-2*q-target[i][0]*target[i][1])===0){ok[i].add(row);tuples[i].push([x,y,row]);}
 };
 for(let r=1;r<q;r++){
  const x=pow(r,2),y=pow(r,3);
  if(mod(pow(x,5)+pow(y,3)))check(x,y,"U");
  check(0,r,"X");check(r,0,"Y");
 }
 return {q,tested,ok:ok.map(x=>[...x].sort().join("")),counts:tuples.map(x=>x.length)};
}

const out=[19,29,31,41,61].map(local);
for(const row of out)assert.deepEqual(row.counts,[0,0,0,0]);
const product=out.reduce((p,r)=>p*r.q,2);
assert.equal(product,85439162);
assert(product>55000000);
console.log({dyadic:counts, aux:out, product});
