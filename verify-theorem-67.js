function verify(B){
 const blocks=B?["S","A",...Array.from({length:B},(_,i)=>"C"+(1+i)),...Array.from({length:B+1},(_,i)=>"D"+(1+i))]:["p","q"];
 const N=blocks.map(b=>"a"+b),P=blocks.flatMap(b=>["x"+b,"y"+b]),V=[...N,...P],adj=new Map(V.map(v=>[v,new Set()])), e=(a,b)=>adj.get(a).add(b), cyc=(a,b)=>{e(a,b);e(b,a)};
 const old=blocks.map(b=>["a"+b,"x"+b,"y"+b]);for(const [a,b,c] of old){e(a,b);e(b,c);}
 let alt;if(!B){e("aq","xp");e("aq","yp");cyc("yp","xq");alt=[["ap","xp"],["yp","xq"]];}else{
  cyc("xS","xA");e("aA","xD1");alt=[["xS","xA"],["aA","xD1","yD1"]];
  for(let i=1;i<=B;i++){e("aD"+i,"xD"+(i+1));alt.push(["aD"+i,"xD"+(i+1),"yD"+(i+1)],["aC"+i,"xC"+i,"yC"+i]);}
  e("aD"+(B+1),"yA");alt.push(["aD"+(B+1),"yA"]);
  for(let i=0;i<=B;i++){const k=i?"aC"+i:"aS";e(k,"xD"+(i+1));e(k,"yD"+(i+1));if(i<B){e(k,"xC"+(i+1));e(k,"yC"+(i+1));}else e(k,"yA");}
 }
 const E=[];for(const [i,a] of P.entries())for(const b of P.slice(i+1))if(adj.get(a).has(b)&&adj.get(b).has(a))E.push([a,b]);for(const a of N)for(const x of adj.get(a)){E.push([a,x]);for(const y of adj.get(x))E.push([a,x,y]);}
 const bit=S=>S.reduce((m,v)=>m|1<<V.indexOf(v),0), patient=bit(P), mb=E.map(bit), ord=x=>E.findIndex(y=>y.join()===x.join()||P.includes(x[0])&&y.length===2&&y[0]===x[1]&&y[1]===x[0]);
 const bitc=m=>{let c=0;while(m){c++;m&=m-1;}return c;};
 const A=[],arcs=[...adj.values()].reduce((s,x)=>s+x.size,0);
 function search(i,m,L){if(i===E.length){A.push([m,L.slice()]);return;}search(i+1,m,L);if(!(m&mb[i])){L.push(i);search(i+1,m|mb[i],L);L.pop();}}search(0,0,[]);
 const idx=[old,alt].map(S=>S.map(ord));if(idx.flat().some(x=>x<0))throw Error("unlisted");
 let m=-1,max=0;for(const [v] of A){const t=bitc(v&patient);if(t>m){m=t;max=0;}if(t===m)max++;}
 const res=[];for(const ndce of [false,true])for(const bud of [B,Infinity])res.push(idx.map(M=>{const plan=M.reduce((s,j)=>s|mb[j],0)&patient;return V.reduce((sum,_,d)=>{
 const dmask=1<<d, live=M.filter(j=>!(mb[j]&dmask));let best=-1;for(const [u,L] of A){if(u&dmask)continue;
 const c=live.filter(j=>!L.includes(j)&&!(ndce&&E[j].length===2&&N.includes(E[j][0])&&L.some(k=>E[k].length===3&&E[k][0]===E[j][0]&&E[k][1]===E[j][1]))).length;
 if(c<=bud)best=Math.max(best,bitc(u&plan));}return sum+best;
 },0);}));
 return{n:V.length,arcs,plans:A.length,m,max,res};
}
console.log([0,1,2].map(verify));
