// Exact Baker cutoff certificate, no real-number approximations.
const rows=[];
for(let q=2n;q<625n;q++){
  let prime=true;
  for(let d=2n;d*d<=q;d++)if(q%d===0n){prime=false;break;}
  if(prime) rows.push(q);
}
const P=rows.reduce((a,b)=>a*b,1n);
if(rows.length!==114 || 6n**4n*625n**114n >= 2n**202n*5n**4n*P)
  throw new Error("Baker constant comparison");
// p/30 - 29/20 >= 101/2 for all p >= 1559, by monotonicity.
if(2n*1559n-3n*29n<30n*101n)
  throw new Error("Exponent cutoff comparison");
console.log({primeCount:rows.length,cutoff:1559,constantFourthPowerLessThan:"2^202"});
