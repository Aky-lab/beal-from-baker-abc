// Exact finite proof under the single numerical abc hypothesis described in beal-one-abc-constant.md.
const E=[3,4,5,7,11,13,17,19,23,29,31,37,41];
const solved=(a,b,c)=>a===3&&b===3||a===4&&b===4||a===3&&b===4&&[4,5,7].includes(c)||a===3&&b===5&&c===5;
function root(x,e){let lo=0n,hi=2n;while(hi**e<=x)hi*=2n;while(hi-lo>1n){const mid=(lo+hi)>>1n;if(mid**e<=x)lo=mid;else hi=mid;}return lo;}
function gcd(x,y){while(y){const t=x%y;x=y;y=t;}return x;}
const mods=[64n,63n,65n,19n,31n,37n,73n];
const masks=new Map();
for(const e of E){masks.set(e,mods.map(q=>{const mask=new Uint8Array(Number(q));for(let i=0n;i<q;i++)mask[Number(i**BigInt(e)%q)]=1;return mask;}));}
const abs=x=>x<0n?-x:x;
let pairs=0,terminal=0,nonprimitive=0; const ledger=[], survivors=[];
for(const a of E)for(const b of E)for(const c of E){
  if(a>b||b>c||solved(a,b,c))continue;
  const den=4*a*b*c-5*(a*b+b*c+a*c);
  if(den<=0)throw new Error('Uncovered low signature');
  const h=Math.floor((40*a*b*c+den-1)/den), U=2n**BigInt(h);
  const ea=BigInt(a),eb=BigInt(b),ec=BigInt(c),B=root(U,eb),C=root(U,ec);
  if(C<2n)continue;
  const masksA=masks.get(a); const before=[pairs,terminal,nonprimitive];
  const bp=[]; for(let y=2n;y<=B;y++)bp.push([y,y**eb]);
  for(let z=2n;z<=C;z++){const Z=z**ec;
    for(const [y,Y] of bp){pairs++;
      for(const A of [Y+Z,abs(Y-Z)]){
        if(A<2n**ea||A>U)continue;
        if(!mods.every((q,i)=>masksA[i][Number(A%q)]))continue;
        terminal++;const x=root(A,ea); if(x**ea!==A)continue;
        if(gcd(y,z)!==1n){nonprimitive++;continue;}
        survivors.push([a,b,c, String(x),String(y),String(z)]);
      }
    }
  }
  ledger.push([a,b,c,h,Number(B),Number(C),pairs-before[0],terminal-before[1],nonprimitive-before[2]]);
}
if(survivors.length)throw new Error(JSON.stringify(survivors));
const result={rows:ledger.length,pairs,terminal,nonprimitive,survivors,ledger};
if (rowsCheck(result)!=='85/12552511/58222/30/0') throw new Error('Ledger mismatch');
function rowsCheck(r){return [r.rows,r.pairs,r.terminal,r.nonprimitive,r.survivors.length].join('/');}
console.log(JSON.stringify(result,null,2));
