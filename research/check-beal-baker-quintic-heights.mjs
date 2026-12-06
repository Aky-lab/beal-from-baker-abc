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


const U65=logI(6n,5n)[1];
function gcd(a,b){return b?gcd(b,a%b):a;}
function check(x,y,t,u,v,X0){
 let a=x*y+x*t+y*t,b=x*y*t,g=gcd(a,b);a/=g;b/=g;
 assert(20n*b>29n*a,'coarse cap unavailable');
 const zCap=(101n*U2*20n*b)/(2n*(20n*b-29n*a)*S)+1n;
 const rCap=(a*zCap/b)+1n;
 const primes=[];let prim=1n;
 for(let q=2n;logI(prim)[0]<=rCap*S;q++){
    if(primes.every(d=>d*d>q||q%d!==0n)){primes.push(q);prim*=q;}
 }
 const kMax=BigInt(primes.length)-1n;
 const d=logI(u+v,v)[0]/u+logI(u+v,u)[0]/v;
 const zMin=logI(X0)[0];
 let fact=1n;prim=1n;let margin=null;
 for(let i=1n;i<=kMax;i++){
   fact*=i;prim*=primes[Number(i-1n)];
   const zP=b*(logI(prim)[0]+d)/a;
   const z=zP>zMin?zP:zMin;
   const [Lfact]=logI(fact);let D;
   if((b-a)*(a*z-b*d)>=i*a*b*S){
      const [,UL]=logI(a*z-b*d,b*S);
      D=a*((b-a)*z+b*d-b*(U65+i*UL-Lfact));
   } else {
      const [,UL]=logI(i*a,b-a);
      D=a*b*(i*S-U65-i*UL+Lfact)+b*b*d;
   }
   assert(D>0n,'Baker profile k='+i+' at '+[x,y,t,u,v].join(','));
   if(!margin||D<margin.D)margin={k:Number(i),D};
 }
 return {signature:[x,y,t].map(Number),input:[u,v].map(Number),excludedHeightAtLeast:X0.toString(),kMax:Number(kMax),worstK:margin.k, marginNumerator:margin.D.toString()};
}
const configs=[
 [3n,5n,23n,2n**23n],[3n,5n,19n,10n**18n],[3n,5n,17n,10n**25n],
 [3n,5n,13n,10n**51n],[4n,5n,7n,10n**23n],[3n,5n,11n,10n**85n]
];
console.log(configs.flatMap(([x,y,t,B])=>[[x,y],[x,t],[y,t]].map(([u,v])=>check(x,y,t,u,v,B))));
