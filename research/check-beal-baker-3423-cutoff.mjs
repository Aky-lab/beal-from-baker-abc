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
const [a,b]=[173n,276n];
// Earlier exact two-cube certificate gives X < 2^(101/2) R^(29/20)
// for all triples satisfying Baker, not only the two-cube family.
assert(101n*U2*5520n < 2n*503n*385n*S,'global log height <385');
assert(a*385n < b*242n,'global log radical <242');
const primes=[];
for(let p=2n;primes.length<60;p++){
  if(primes.every(q=>q*q>p||p%q!==0n))primes.push(p);
}
assert(logI(primes.reduce((c,p)=>c*p,1n))[0]>242n*S,'k <=59');

const U65=logI(6n,5n)[1];
function check(u,v,C){
  const d=logI(u+v,v)[0]/u+logI(u+v,u)[0]/v;
  const zMin=23n*logI(C)[0];
  assert((b-a)*(a*zMin-b*d)>59n*a*b*S,'strict derivative on the entire range');
  let fact=1n,prim=1n,margin=null;
  for(let i=1n;i<60n;i++){
    fact*=i;prim*=primes[Number(i-1n)];
    const zP=b*(logI(prim)[0]+d)/a;
    const z=zP>zMin?zP:zMin;
    const [Lfact]=logI(fact),[,UL]=logI(a*z-b*d,b*S);
    const D=(b-a)*z+b*d-b*(U65+i*UL-Lfact);
    assert(D>0n,'Baker profile k='+i);
    if(!margin||D<margin.D)margin={k:Number(i),D};
  }
  return {inputExponents:[Number(u),Number(v)],cutoff:Number(C-1n),worstK:margin.k, marginNumerator:margin.D.toString()};
}
console.log([check(4n,23n,9876n),check(3n,23n,9845n),check(3n,4n,6965n)]);
