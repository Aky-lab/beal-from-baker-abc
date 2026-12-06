// Independent Frobenius-table replay for x^5+y^3=z^11.
import assert from "node:assert/strict";
function table(q, direct=false){
  const mod=x=>((x%q)+q)%q;
  function pow(a,n){let r=1;while(n){if(n%2)r=mod(r*a);a=mod(a*a);n=Math.floor(n/2);}return r;}
  const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
  function rem(a,b){a=a.slice();const inv=pow(b.at(-1),q-2);for(let i=a.length-b.length;i>=0;i--){
    const t=mod(a[i+b.length-1]*inv);for(let j=0;j<b.length;j++)a[i+j]=mod(a[i+j]-t*b[j]);}return trim(a);}
  function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return a;}
  function mul(a,b,f){const c=Array(Math.max(0,a.length+b.length-1)).fill(0);
    for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);return rem(c,f);}
  function polyPow(a,n,f){let b=[1];while(n){if(n%2)b=mul(a,b,f);a=mul(a,a,f);n=Math.floor(n/2);}return b;}
  function style(f){
    let out=[],g=[0,1],n=f.length-1;
    for(let d=1;d<=n;d++){g=polyPow(g,q,f);const a=g.slice();while(a.length<2)a.push(0);
      a[1]=mod(a[1]-1);const deg=gcd(f,trim(a)).length-1;
      const t=(deg-out.filter(k=>d%k===0).reduce((a,b)=>a+b,0))/d;assert(t>=0&&Number.isInteger(t));
      for(let j=0;j<t;j++)out.push(d);
      if(out.reduce((a,b)=>a+b,0)===n)break;
    }assert.equal(out.reduce((a,b)=>a+b,0),n);return out;}
  const f=(x,z)=>{let a=Array(12).fill(0);a[0]=mod(-25*x);a[1]=mod(33*z*z);a[6]=mod(-11*z);a[11]=mod(3);return a;};
  const div1=a=>{const b=a.slice(1);for(let i=b.length-2;i>=0;i--)b[i]=mod(b[i]+b[i+1]);assert.equal(mod(a[0]+b[0]),0);return b;};
  const eight=style(div1(div1(div1(f(1,1))))),mulInv55=pow(mod(55),q-2);
  const F=Array.from({length:q-1},(_,i)=>i+1),cube=new Set(F.map(x=>pow(x,3)));
  const byBranch={U:new Set(),X:new Set(),Y:new Set(),Z:new Set()}, unitPairs=new Map();
  const join=a=>a.sort((a,b)=>a-b).join("+");
  for(const z of F)if(cube.has(pow(z,11)))byBranch.X.add(join(style(f(0,z))));
  for(const x of F)if(cube.has(mod(-pow(x,5))))byBranch.Z.add(join(style(f(x,0))));
  for(const u of F)byBranch.Y.add(join([...eight,...style([mod(u*u*mulInv55),0,0,1])]));
  let comparisons=0;
  if(direct)for(const z of F)for(const x of F){
    const c=mod(pow(z,11)-pow(x,5));if(!cube.has(c))continue;
    unitPairs.set(x+q*z,join(style(f(x,z))));comparisons++;
  }
  for(const w of F)if(w!==1){
    const typ=join(style(f(pow(w,2),w)));
    for(const u of F){
      const c=mod(mod(pow(u,55)*pow(w,10))*(w-1));if(!cube.has(c))continue;
      byBranch.U.add(typ);
      if(direct){
        const x=mod(pow(u,11)*pow(w,2)),z=mod(pow(u,5)*w),k=x+q*z;
        assert.equal(unitPairs.get(k),typ);unitPairs.delete(k);
      }
    }
  }
  assert.equal(unitPairs.size,0);
  return {byBranch,comparisons};
}
let comparisons=0;
const tested=[2,7,13,17,19,23,29,31,37,41,43];
for(const q of tested)comparisons+=table(q,true).comparisons;
const two=table(2).byBranch;
assert.equal([...two.U].join(""),"");
assert.equal([...two.X].join(""),"1+2+4+4");
assert.equal([...two.Y].join(""),"1+2+3+5");
assert.equal([...two.Z].join(""),"1+10");
const triggers=[[23,Array(11).fill(1).join("+")],[37,"1+5+5"],[43,"1+2+2+2+2+2"],
  [67,Array(11).fill(1).join("+")],[89,Array(11).fill(1).join("+")],[109,"1+2+2+2+2+2"]];
for(const [q,typ] of triggers){const b=table(q).byBranch;
  assert(b.Z.has(typ)&&!b.U.has(typ)&&!b.X.has(typ)&&!b.Y.has(typ));}
assert.equal(triggers.slice(0,5).reduce((p,[q])=>p*q,1),218204059);
assert.equal(43*67*89*109,27948581);
console.log({comparisons,triggers:triggers.length});
