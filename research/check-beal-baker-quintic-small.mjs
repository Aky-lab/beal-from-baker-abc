// Exact bounded closures for (3,5,17),(3,5,19),(4,5,7).
function mod(a,n){return (a%n+n)%n;}
function ipow(a,k){return BigInt(a)**BigInt(k);}
function residuePower(a,k,m){let x=1;for(let i=0;i<k;i++)x=x*a%m;return x;}
function rootIs(n,k){
 if(n<0n){if(k%2===0)return false;n=-n;}
 if(n<2n)return n===1n; // zero excluded
 let lo=1n,hi=2n;
 while(hi**BigInt(k)<n)hi*=2n;
 while(lo<hi){const mid=(lo+hi)>>1n;if(mid**BigInt(k)<n)lo=mid+1n;else hi=mid;}
 return lo**BigInt(k)===n;
}
function gcd(a,b){while(b){let r=a%b;a=b;b=r;}return a;}
function run(a,b,c,Bmax,Cmax,H,signs){
 if(ipow(Bmax+1,b)<H||ipow(Cmax+1,c)<H)throw Error('narrow base cutoff');
 const baseMods=a===3?[9,7,13,19,31,37,43,61,67,73,79,97]:[16,5,13,17,29,37,41,53,61,73,89,97];
 const tables=baseMods.map(m=>{
    const powerA=new Set(Array.from({length:m},(_,i)=>residuePower(i,a,m)));
    const powerB=Array.from({length:m},(_,i)=>residuePower(i,b,m));
    return {m,powerA,powerB};
 });
 let trials=0,crtNodes=0,rootTests=0;
 const calcB=Array.from({length:Bmax+1},(_,i)=>ipow(i,b));let found=[];
 for(let C=2;C<=Cmax;C++){
   const Cp=ipow(C,c);
   if(Cp>=H)continue;
   for(const [s,t] of signs){ // A^a = s*C^c + t*B^b
     trials++;
     const rs=tables.map(({m,powerA,powerB})=>{
       const allowed=powerB.map((v,B)=>(C%m===0&&B===0)?false:powerA.has(mod(s*residuePower(C%m,c,m)+t*v,m)));
       return {m,allowed,residues:allowed.flatMap((ok,i)=>ok?[i]:[])};
     }).sort((x,y)=>x.residues.length/x.m-y.residues.length/y.m);
     if(!rs[0].residues.length)continue;
     function walk(r,M,k){
       crtNodes++;
       if(M>Bmax){
         if(r<2||r>Bmax)return;
         for(let j=k;j<rs.length;j++)if(!rs[j].allowed[r%rs[j].m])return;
         if(gcd(r,C)!==1)return;
         const z=BigInt(s)*Cp+BigInt(t)*calcB[r];
         if(z===0n||z===1n||z===-1n||z>=H||z<=-H)return;
         rootTests++;if(rootIs(z,a))found.push([r,C,s,t,z.toString()]);return;
       }
       if(k>=rs.length)throw Error('insufficient CRT primes');
       const {m,residues}=rs[k];let inv=1;
       while(M*inv%m!==1)inv++;
       for(const v of residues){
          const x=r+M*mod((v-r%m)*inv,m);
          if(x<=Bmax)walk(x,M*m,k+1);
       }
     }
     walk(0,1,0);
   }
 }
 if(found.length)throw Error(JSON.stringify(found));
 return {signature:[a,b,c],height:H.toString(),signedBasesC:trials,crtNodes,rootTests,found:0};
}
console.log([
 run(3,5,19,3981,8,10n**18n,[[1,-1],[-1,-1]]),
 run(3,5,17,99999,29,10n**25n,[[1,-1],[-1,-1]]),
 run(4,5,7,39810,1930,10n**23n,[[1,1],[1,-1],[-1,1]])
]);