const assert=(a,s)=>{if(!a)throw Error(s);};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const lcm=(a,b)=>a/gcd(a,b)*b;
const A=53000n, B=8750n, C0=7181761481074909451n;
const H=A**28n/B**27n;

const ratioN=12n**36n,ratioD=7n**21n*5n**15n;
const cmp=(k,c,n,d)=>ratioN**d * 2n**(k*(105n*d-71n*n)) > ratioD**d*c**(71n*d);
assert(!cmp(86n,3300n,27n,20n)&&!cmp(86n,8750n,4n,3n),'threshold not 86');
assert(cmp(87n,3300n,27n,20n)&&cmp(87n,8750n,4n,3n)&&cmp(87n,53000n,9n,7n),'piecewise crossover at 2^87');
assert(53000n>52261n&&8750n>3589n&&53000n>3300n,'pointwise comparisons');

assert(H<2n**86n && A**49n<C0**13n,'universal caps');
function iroot(x,e){
 if(x<=1n)return x;
 let g=1n<<BigInt(Math.ceil(x.toString(2).length/Number(e)));
 while(true){const h=((e-1n)*g+x/g**(e-1n))/e;if(h>=g)return g;g=h;}
}
function cap(i,j,k,u,v,a,n,d){
 const ell=lcm(lcm(i,j),k), S=ell/i+ell/j+ell/k;
 const ep=ell*d-n*S, uexp=n*ell/u,vexp=n*ell/v;
 assert(ep>0n,'positive exponent');
 const rhs=a**(d*ell)*v**uexp*u**vexp/(u+v)**(uexp+vexp);
 if(H**ep<=rhs)return H;
 let lo=0n,hi=H;
 while(lo+1n<hi){const m=(lo+hi)>>1n;if(m**ep<=rhs)lo=m;else hi=m;}
 assert(lo**ep<=rhs&&(lo+1n)**ep>rhs,'cap certification');
 return lo;
}
const isP=k=>{for(let i=2;i*i<=k;i++)if(k%i===0)return false;return true;};
const marks=Array.from({length:83},(_,i)=>i+3).filter(k=>k===4||(k%2&&isP(k))).map(BigInt);
const excluded=new Set(['3,4,4','3,4,5','3,4,7','3,5,5','4,4,5']);
let rows=[],orients=0,all=[];
for(const i of marks)for(const j of marks)for(const k of marks){
 if(i>j||j>k||i===k||(i===3n&&j===3n)||excluded.has([i,j,k].join(',')))continue;
 if(7n*(i*j+i*k+j*k)<=4n*i*j*k)continue;
 const old=cap(i,j,k,j,k,3300n,27n,20n);
 const row0=[i,j,k], seen=new Set();
 let top=0n;
 for(const out of [0,1,2]){
  if(seen.has(row0[out]))continue;
  seen.add(row0[out]);const [u,v]=row0.filter((_,s)=>s!==out);
  const c4=cap(i,j,k,u,v,B,4n,3n);
  const upper=cap(i,j,k,u,v,A,9n,7n);
  const lower=[C0,(2n**k)-1n,old,c4].reduce((x,y)=>x>y?x:y);
  if(upper>lower){orients++;all.push([[i,j,k].join(','),String(row0[out]),String(lower),String(upper)]);if(upper>top)top=upper;}
 }
 if(top){const Y=Number(iroot(top,j)),Z=Number(iroot(top,k));
  assert(Number.isSafeInteger(Y)&&Number.isSafeInteger(Z),'safe base loop limits');
  assert(BigInt(Y)**j<=top&&BigInt(Y+1)**j>top&&BigInt(Z)**k<=top&&BigInt(Z+1)**k>top,'base bounds');
  rows.push({i,j,k,top,Y,Z});}
}
assert(rows.length===20&&orients===53,'nonempty profiles');


const mod=(a,m)=>(a%m+m)%m;
const pp=(a,e,m)=>{let b=1;a%=m;for(;e;e>>=1,a=a*a%m)if(e&1)b=b*a%m;return b;};
const modsByI={3:[9,7,19,37,73,109,127,163],4:[16,5,17,29,53,73,89,97]};
let pairs=0, rootTests=0, hits=0, wheelPass=0;
for(const {i,j,k,top,Y,Z} of rows){
 const mods=modsByI[Number(i)], ni=Number(i),nj=Number(j),nk=Number(k);
 const data=mods.map(m=>{
   const powers=new Uint8Array(m),yResid=new Uint8Array(m),zResid=new Uint8Array(m);
   for(let a=0;a<m;a++){powers[pp(a,ni,m)]=1;yResid[a]=pp(a,nj,m);zResid[a]=pp(a,nk,m);}
   return {m,powers,yResid,zResid};
 });
 const [base1,base2]=data;
 const wheel=base1.m*base2.m;
 for(let z=2;z<=Z;z++){
   const Ymax=j===k?Math.min(Y,z-1):Y;
   if(Ymax<2)continue;
   pairs+=Ymax-1;
   const zr=data.map(({m,zResid})=>zResid[z%m]);
   const zz=BigInt(z)**k;
   for(const sign of [-1,1]){
    for(let a=0;a<wheel;a++){
     const g1=mod(base1.yResid[a%base1.m]+sign*zr[0],base1.m),
           g2=mod(base2.yResid[a%base2.m]+sign*zr[1],base2.m);
     const direct=base1.powers[g1]&&base2.powers[g2]; const opposite=sign===-1&&base1.powers[mod(-g1,base1.m)]&&base2.powers[mod(-g2,base2.m)]; if(!direct&&!opposite)continue;
     for(let y=a<2?a+wheel:a;y<=Ymax;y+=wheel){
      wheelPass++;
      let good=true;
      for(let s=2;s<data.length;s++){
       const {m,powers,yResid}=data[s], v=mod(yResid[y%m]+sign*zr[s],m);
       if(!powers[v]&&(sign===1||!powers[mod(-v,m)])){good=false;break;}
      }
      if(!good)continue;
      let t=BigInt(y)**j+BigInt(sign)*zz;
      if(t<0n)t=-t;
      if(t<2n**i||t>top||gcd(BigInt(y),BigInt(z))!==1n)continue;
      rootTests++;const x=iroot(t,i);
      assert(x**i<=t&&(x+1n)**i>t,'terminal root bracket');
      if(x**i===t){hits++;console.log(JSON.stringify({hit:[String(x),y,z,[i,j,k].join(','),sign]}));}
     }
    }
   }
 }
}
assert(pairs===170539140,'total full pairs');
assert(rootTests===43698,'total exact root tests');
assert(hits===0,'no primitive hits');
console.log(JSON.stringify({outerBound:String(H),orients,rows:rows.map(({i,j,k,top,Y,Z})=>[[i,j,k].join(','),String(top),Y,Z]),pairs,wheelPass,rootTests,hits}));

