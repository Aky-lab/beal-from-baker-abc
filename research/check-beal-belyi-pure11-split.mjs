
const F=[1,0,0,-55,-165,-594,-1100,-2145,-2475,-2970,-1782,-1215], H=55000000n;
function mod(a,q){return (a%q+q)%q;}
function pow(x,n,q){let y=1;x=mod(x,q);for(;n;n=Math.floor(n/2),x=x*x%q)if(n%2)y=y*x%q;return y;}
function ev(f,t,q){let u=0;for(let i=f.length-1;i>=0;i--)u=mod(u*t+f[i],q);return u;}
function prime(q){if(q<2)return false;for(let d=2;d*d<=q;d++)if(q%d===0)return false;return true;}
function fullySplitPossible(q){
 const count=new Uint8Array(q);let nr8=0,qr=[];
 for(let t=0;t<q;t++){
   const k=ev(F,t,q);count[k]++;
   if(q%3===1&&ev(F.slice(3),t,q)===0)nr8++;
   if(q%5===1&&mod(3*t*t+t+1,q)===0)qr.push(t);
 }
 let good=[];for(let k=2;k<q;k++)if(count[k]===11)good.push(k);
 let a=qr.length===2&&pow(mod((1-5*qr[0])*pow(1-5*qr[1],q-2,q),q),(q-1)/5,q)===1;
 let b=nr8===8&&q%3===1;
 return {good,a,b};
}
const rows=Array.from({length:10},(_,i)=>({j:i+1,D:3*5**(i+1),forced:[],prod:1n}));
for(let q=23;q<=50000&&rows.some(r=>r.prod<=H);q+=11){
 if(!prime(q))continue;
 const hits=rows.filter(r=>r.prod<=H&&pow(r.D,(q-1)/11,q)===1);
 if(!hits.length)continue;
 const {good,a,b}=fullySplitPossible(q);
 if(good.length||a||b)continue;
 for(const r of hits){r.forced.push(q);r.prod*=BigInt(q);}
}
if(rows.some(r=>r.prod<=H))throw Error("affine field still feasible");
console.log(rows.map(r=>({...r,prod:r.prod.toString()})));
