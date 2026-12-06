// Exact finite checks for the signed-line splitting at 13.
const p=13, mod=(x,n=p)=>((x%n)+n)%n;
const chi=x=>{x=mod(x); if(!x)return 0; for(let a=1;a<p;a++)if(mod(a*a)===x)return 1; return -1;};
const assert=(x,m)=>{if(!x)throw Error(m);};
const v=[...Array.from({length:p},(_,j)=>[1,j]),[0,1]];
const C=v.map(([a,b])=>v.map(([c,d])=>chi(a*d-b*c)));
const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0);
const rank=(A,p)=>{A=A.map(r=>r.map(x=>mod(x,p))); let k=0;
  for(let j=0;j<A[0].length&&k<A.length;j++){
    const i=A.findIndex((r,i)=>i>=k&&r[j]!==0); if(i<0)continue;
    [A[i],A[k]]=[A[k],A[i]];
    const z=Array.from({length:p},(_,b)=>b).find(b=>mod(b*A[k][j],p)===1);
    A[k]=A[k].map(a=>mod(z*a,p));
    for(let i=k+1;i<A.length;i++){const c=A[i][j]; A[i]=A[i].map((a,h)=>mod(a-c*A[k][h],p));}
    k++;
  } return k;
};
for(let i=0;i<14;i++)for(let j=0;j<14;j++){
  assert(C[i][j]===C[j][i],"symmetry");
  assert(dot(C[i],C[j])===(i===j?13:0),"conference square");
}
let matrices=0;
for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++){
  const delta=chi(a*d-b*c); if(!delta)continue; matrices++;
  const images=v.map(([x,y])=>[mod(a*x+b*y),mod(c*x+d*y)]);
  const line=images.map(([x,y])=>x?v.findIndex(([z,w])=>z===1&&mod(w*x)===y):13);
  const sign=images.map(([x,y])=>chi(x||y));
  for(let i=0;i<14;i++)for(let j=0;j<14;j++)
    assert(C[line[i]][line[j]]===delta*sign[i]*sign[j]*C[i][j],"GL2 covariance");
}
assert(matrices===26208,"GL2 size");
for(const sign of [-1,1]){
  const eig=C.map((r,i)=>r.map((x,j)=>x-(i===j?sign:0)));
  assert(rank(eig,3)===7,"seven dimensional line eigenspace");
  // B swaps the two tensor blocks.
  const prod=Array.from({length:28},(_,i)=>Array.from({length:28},(_,j)=>
    (Math.floor(i/14)!==Math.floor(j/14)? C[i%14][j%14]:0)-(i===j?sign:0)));
  assert(rank(prod,3)===14,"fourteen dimensional product eigenspace");
}
const B=[[0,1],[1,0]];
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
for(const g of [[[0,-1],[1,0]],[[1,0],[0,-1]]])
  assert(mul(g,B).every((r,i)=>r.every((a,j)=>a===-mul(B,g)[i][j])),"D4 covariance");
console.log("Passed: 26,208 GL2 matrices, D4 generators, and eigenspace ranks 7 and 14.");
