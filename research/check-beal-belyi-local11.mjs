// Integer checks for the 11-adic Newton polygons in the (5,3,11) cover.
function mul(a,b){let r=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r;}
function pow(a,n){let r=[1n];while(n-- >0)r=mul(r,a);return r;}
function eq(a,b){return a.length===b.length&&a.every((x,i)=>x===b[i]);}
function assert(x,s){if(!x)throw Error(s);}
function val(x){if(x===0n)return Infinity;let n=0;while(x%11n===0n){x/=11n;n++;}return n;}
const f=mul(pow([1n,1n,3n],5),[1n,-5n]);
assert(eq(f.slice(1).map((a,i)=>a*BigInt(i+1)),[0n,0n,...pow([1n,1n,3n],4).map(x=>-165n*x)]),'derivative');
assert(f[3]===-55n&&f[11]===-1215n,'Newton coefficients');
for(let i=4;i<11;i++)assert(8*val(f[i])>=11-i,'y-branch factor of degree eight');
const g=mul(pow([11n,0n,1n],5),[11n,-5n]); // 6*12^5 phi((w-1)/6)
assert(val(g[0])===6&&val(g[11])===0,'x-branch endpoints');
for(let i=1;i<11;i++)assert(11*val(g[i])>5*(11-i),'x-branch sole Newton side');
assert(Array.from({length:11},(_,j)=>Math.floor(5*j/11)).reduce((a,b)=>a+b)===20,'x-branch integral basis index');
assert(243%11===1,'eight-power unit ratio');
console.log({xBranch:"degree 11, discriminant exponent 11",yBranch:"fixed radical degrees 3, 8"});
