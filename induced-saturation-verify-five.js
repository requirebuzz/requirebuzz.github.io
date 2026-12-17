const assert = (x, label) => { if (!x) throw Error(label); };
function combinations(a, k) {
  if (k === 0) return [[]];
  return a.flatMap((x,i) => combinations(a.slice(i+1),k-1).map(z => [x,...z]));
}
function permutations(a) {
  if (!a.length) return [[]];
  return a.flatMap((x,i) => permutations(a.filter((_,j)=>i!==j)).map(z=>[x,...z]));
}
function weakWords(n) {
  const out=[];
  for(let x=0;x<n**n;x++) {
    const w=Array.from({length:n},(_,i)=>Math.floor(x/n**i)%n);
    if(Math.max(...w)+1===new Set(w).size) out.push(w);
  }
  return out;
}
function ranks(w) {
  const sorted=[...new Set(w)].sort((a,b)=>a-b);
  return w.map(x=>sorted.indexOf(x));
}
const V=[0,1,2,3,4], triples=combinations(V,3);
const index=new Map(triples.map((t,i)=>[t.join(""),i]));
const permMaps=permutations(V).map(p=>triples.map(t=>
  index.get(t.map(i=>p[i]).sort((a,b)=>a-b).join(""))));
function canon(x) {
  return Math.min(...permMaps.map(p=>
    p.reduce((y,i,j)=> y | (((x>>j)&1)<<i),0)));
}
const canonical=Array.from({length:1024},(_,x)=>canon(x));
const on=[0,1],off=[2,3];
const forced=triples.reduce((x,t,i)=>x|(on.every(v=>t.includes(v))?(1<<i):0),0);
const free=triples.flatMap((t,i)=>(on.every(v=>t.includes(v))||
  off.every(v=>t.includes(v)))?[]:[i]);
assert(free.length===4,"fixed pair split");
const exceptional=new Set(Array.from({length:16},(_,m)=>
  canonical[free.reduce((x,i,j)=>x|(((m>>j)&1)<<i),forced)]));
const rules={7:4123,15:73,31:4283,79:302,87:111,95:67,223:3502};
assert([...exceptional].sort((a,b)=>a-b).join()===
 Object.keys(rules).join(),"seven types");

const U=weakWords(3), W=weakWords(5);
assert(U.length===13 && W.length===541,"order type counts");
const Uindex=new Map(U.map((t,i)=>[t.join(""),i]));
const all=(1<<U.length)-1;
for(const [H0,f] of Object.entries(rules)) {
  const H=Number(H0); let cover=0;
  for(const w of W) {
    const patterns=triples.map(t=>Uindex.get(ranks(t.map(i=>w[i])).join("")));
    const E=patterns.reduce((x,p,j)=>x|(((f>>p)&1)<<j),0);
    assert(canonical[E]!==H,"avoid "+H);
    for(let j=0;j<10;j++) if(canonical[E^(1<<j)]===H) cover|=1<<patterns[j];
  }
  assert(cover===all,"witness "+H);
  console.log(H, f, cover);
}
