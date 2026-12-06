
const models=[
 ["864a1",[0,0,0,-3,6],[2,-2,6,-6]],
 ["864b1",[0,0,0,-24,48],[1,-1,3,-3,2,-2,6,-6]],
 ["864c1",[0,0,0,24,-16],[2,-2,6,-6]],
];
const mod=(a,q)=>(a%q+q)%q;
const prime=q=>q>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(q))-1)},(_,i)=>i+2).every(t=>q%t);
function pow(x,n,q){let y=1;for(;n;n>>=1,x=x*x%q)if(n&1)y=y*x%q;return y;}
function tables(q){
 let leg=Array(q).fill(-1);leg[0]=0;
 const squares=new Set();
 for(let x=0;x<q;x++){const y=x*x%q;squares.add(y);if(y)leg[y]=1;}
 const L=x=>leg[mod(x,q)];
 function trace([a1,a2,a3,a4,a6]){let t=0;for(let x=0;x<q;x++)t-=L((a1*x+a3)**2+4*(x*x*x+a2*x*x+a4*x+a6));return t;}
 const power=new Set(Array.from({length:q},(_,i)=>pow(i,13,q)));
 const traces=new Set([mod(L(-3)*(q+1),13)]);
 const rows=[];
 for(const a of squares)for(let b=0;b<q;b++){
  let t=(a*a+b*b*b)%q;
  if(t===0){if(a&&b)rows.push([a,b,0,1]);}
  else if(power.has(t)){
    const e=mod(trace([0,0,0,3*b,-2*a]),13);
    traces.add(e);rows.push([a,b,t,e]);
  }
 }
 return {L,trace,traces,rows};
}
let qs=Array.from({length:128},(_,q)=>q).filter(q=>q>=5&&q!==13&&prime(q)).map(q=>[q,tables(q)]);
const at13=tables(13);
let pass=[],fail=[];
for(const [id,model,ds] of models)for(const d of ds){
 const killer=qs.find(([,T])=>!T.traces.has(mod(T.L(d)*T.trace(model),13)));
 if(killer)fail.push({id,d,q:killer[0]});
 else {
   const a13=at13.L(d)*at13.trace(model), r=at13.rows.filter(([, ,t,e])=>e===mod(a13,13));
   pass.push({id,d,a13,rows:r.map(s=>s.slice(0,3))});
 }
}

if(JSON.stringify(pass.map(a=>[a.id,a.d,a.a13,[...new Set(a.rows.map(v=>v[2]))]]))!==JSON.stringify([["864a1",2,0,[8]],["864b1",-6,3,[1]],["864c1",2,-1,[9]],["864c1",-6,-1,[9]]])||pass.some(a=>a.rows.some(([a,b])=>!a||!b)))throw Error("unexpected local table");
console.log({pass,fail});
