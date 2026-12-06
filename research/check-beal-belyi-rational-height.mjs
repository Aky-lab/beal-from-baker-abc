
const H=10n**85n,ZMAX=55000000;
function mod(x,q){return (x%q+q)%q;}
function pow(x,n,q){let y=1;for(;n;n>>=1,x=x*x%q)if(n&1)y=y*x%q;return y;}
function poly(b,z,q){return mod(3*pow(b,11,q)-11*z*pow(b,6,q)+33*z*z*b,q);}
function cube(n){
 n=n<0n?-n:n;
 if(n<8n)return false;
 let l=2n,h=1n<<BigInt(Math.ceil(n.toString(2).length/3));
 while(l<h){let m=(l+h)>>1n;if(m**3n<n)l=m+1n;else h=m;}
 return l**3n===n;
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
const moduli=[25,9,7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163,181];
const cubes=moduli.map(q=>new Set(Array.from({length:q},(_,k)=>mod(pow(25,5,q)*pow(k,3,q),q))));
let solved=[],nodes=0,term=0,test=0,forced=0;
for(let beta=-53;beta<=53;beta++)if(beta){
 const rows=moduli.map((q,i)=>{
    const b=mod(beta,q),allowed=Array.from({length:q},(_,z)=>q===25?poly(b,z,q)===0:
      cubes[i].has(mod(pow(25,5,q)*pow(z,11,q)-pow(poly(b,z,q),5,q),q)));
    return {q,allowed,list:allowed.flatMap((v,i)=>v?[i]:[])};
 }).sort((a,b)=>a.list.length/a.q-b.list.length/b.q);
 if(!rows[0].list.length){forced++;continue;}
 const B=BigInt(beta),A=3n*B**11n,L=-11n*B**6n,Q=33n*B;
 function walk(r,M,k){
   nodes++;
   if(M>ZMAX){
     if(r<2||r>ZMAX)return;
     for(let i=k;i<rows.length;i++)if(!rows[i].allowed[r%rows[i].q])return;
     term++;
     const z=BigInt(r),N=A+L*z+Q*z*z;
     if(N%25n)throw Error('missing divisibility check');
     const x=N/25n;
     if(x>=-1n&&x<=1n||gcd(x,z)!==1n||z**11n>=H||x**5n>=H||x**5n<=-H)return;
     const Y=z**11n-x**5n;if(Y>=H||Y<=-H)return;
     test++;if(cube(Y))solved.push([beta,x.toString(),r,Y.toString()]);
     return;
   }
   if(k===rows.length)throw Error('not enough moduli');
   const {q,list}=rows[k];let inv=1;
   while(M*inv%q!==1)inv++;
   for(const v of list){let R=r+M*mod((v-r%q)*inv,q);if(R<=ZMAX)walk(R,M*q,k+1);}
 }
 walk(0,1,0);
}

if(solved.length||nodes!==19768176||term!==39||test!==2)throw Error("unexpected rational branch");
console.log({nodes,term,test,forced,solved});
