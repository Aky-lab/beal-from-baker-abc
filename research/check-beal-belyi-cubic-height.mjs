
function cubeRoot(n){let s=n<0n?-1n:1n;n*=s;let l=0n,h=1n;while(h**3n<n)h*=2n;while(l<h){let m=(l+h)>>1n;if(m**3n<n)l=m+1n;else h=m;}return l**3n===n?s*l:null;}
function sqrt(n){if(n<0n)return null;let l=0n,h=1n;while(h*h<n)h*=2n;while(l<h){let m=(l+h)>>1n;if(m*m<n)l=m+1n;else h=m;}return l*l===n?l:null;}
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function search(D,d,B,C){
 const den=3n*d,F=den**5n,G=F*F,H=10n**85n;
 function mul([a,b,c],[x,y,z]){return [a*x+D*(b*z+c*y),a*y+b*x+D*c*z,a*z+b*y+c*x];}
 let looked=0,lin=0,degenerate=0,zCandidates=0,Pzero=0,xCandidates=0,triples=[];
 for(let a=-162n;a<=162n;a++)for(let b=-B;b<=B;b++)for(let c=-C;c<=C;c++){
  if(!b&&!c)continue;
  looked++;
  const I=[a*d,b*d,c],I2=mul(I,I),I4=mul(I2,I2),I5=mul(I4,I),I6=mul(I5,I),I11=mul(I5,I6);
  const P=I11[1]*I[2]-I11[2]*I[1],Q=I6[1]*I[2]-I6[2]*I[1];
  let Z=[];
  if(Q){const A=3n*P,L=11n*F*Q;if(A%L===0n){Z.push(A/L);lin++;}}
  else if(P){Pzero++;}
  else {
   degenerate++;const k=I[1]?1:2,A=33n*G*I[k],L=-11n*F*I6[k],C0=3n*I11[k];const R=sqrt(L*L-4n*A*C0);
   if(R!==null)for(const p of new Set([-L+R,-L-R]))if(p%(2n*A)===0n)Z.push(p/(2n*A));
  }
  for(const z of Z){
   if(z<2n||z>55000000n||z**11n>=H)continue;
   if([1,2].some(k=>3n*I11[k]-11n*z*F*I6[k]+33n*z*z*G*I[k]!==0n))continue;
   zCandidates++;
   const Xnum=3n*I11[0]-11n*z*F*I6[0]+33n*z*z*G*I[0],div=25n*den**11n;
   if(Xnum%div)continue;
   let x=Xnum/div;if(x>=-1n&&x<=1n)continue;
   xCandidates++;
   const y=cubeRoot(z**11n-x**5n);
   if(y!==null)triples.push([a,b,c,x,y,z,gcd(x,z)].map(String));
  }
 }
 return {D:Number(D),looked,lin,degenerate,Pzero,zCandidates,xCandidates,triples};
}

if(!(3n*3n**11n>11n*3n**6n*2n**5n+33n*3n*2n**10n+25n*2n**11n && 10n**85n<36n**55n && 55000000n**11n>10n**85n))throw Error("height scaling");
const out=[search(55n,1n,54n,18n),search(605n,11n,21n,28n)];
if(out.some(a=>a.zCandidates||a.triples.length)||out[0].looked!==1310400||out[1].looked!==796250)throw Error("unexpected cubic branch");
console.log(out);
