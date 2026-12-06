// Certification of the fixed-base Baker cutoff for (3,4,23), using only BigInt.
const S=10n**32n;
function core(n,d){ // 1 <= n/d <= 2
  if(n<d||n>2n*d)throw Error('log range reduction');
  const a=n-d,b=n+d,a2=a*a,b2=b*b;
  let u=a,v=b,L=0n;
  for(let j=0n;j<48n;j++){
    L+=(2n*S*u)/((2n*j+1n)*v);
    u*=a2;v*=b2;
  }
  // 48 floors and the tail: 2 * (1/3)^97 / (97 * (1-1/9)) < 1/S.
  return [L,L+49n];
}
const [L2,U2]=core(2n,1n);
function logI(n,d=1n){
  if(n<d){const [a,b]=logI(d,n);return [-b,-a];}
  let j=0n;while(n>=2n*d){d*=2n;j++;}
  const [a,b]=core(n,d);return [a+j*L2,b+j*U2];
}
function assert(p,label){if(!p)throw Error(label);}



assert(101n*U2*20n<2n*(35n-29n)*117n*S,'coarse comparison when log R >=117');
const U65=logI(6n,5n)[1];
let prim=1n,fact=1n,primes=[],worst=null;
for(let q=2n;logI(prim)[0]<=117n*S;q++){
 if(!primes.every(d=>d*d>q||q%d!==0n))continue;
 primes.push(q);prim*=q;let k=BigInt(primes.length);fact*=k;
 const L=logI(prim)[0];
 if(L>117n*S)break;
 if(k<3n)continue; // all three bases >1, pairwise coprime
 const [Lf]=logI(fact);let D;
 if(3n*L>=4n*k*S){
   const [,U]=logI(L,S);
   D=3n*L-4n*(U65+k*U-Lf);
 } else {
   const [,U]=logI(4n*k,3n);
   D=4n*(k*S-U65-k*U+Lf);
 }
 assert(D>0n,'universal exponent gate at k='+k);
 if(!worst||D<worst.D)worst={k,D};
}
console.log({largestK:primes.length-1, smallestMarginIndex:Number(worst.k), marginNumerator:worst.D.toString()});
const family=[[3,3],[3,4],[3,5]];
const R=[3,4,5,7,11,13,17,19,23,29];const rest=[];
for(const a of R)for(const b of R)for(const c of R)if(a<=b&&b<=c){
 if(7*(a*b+a*c+b*c)<=4*a*b*c)continue;
 if(family.some(([x,y])=>x===a&&y===b))continue;
 rest.push([a,b,c]);
}
console.log(rest);
