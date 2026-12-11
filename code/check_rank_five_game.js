// Exact BigInt check of the nine-player rank-five game of Section 6 (Theorem 2):
// class conditions, rank five and the Bellman equations of the nine-state public signal.
// Usage: node check_rank_five_game.js
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let r=a%b;a=b;b=r;}return a;};
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return [a/d,b/d];};
const Z=q(0),O=q(1),plus=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],minus=(a,b)=>plus(a,neg(b)),times=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const sum=a=>a.reduce(plus,Z), cyclic=n=>(n+3)%3, fmt=x=>x.join("/");
const A=[[Z,q(2),q(-1)],[q(-1),Z,q(2)],[q(2),q(-1),Z]], B=[[Z,q(3,2),q(-1,2)],[q(-1,2),Z,q(3,2)],[q(3,2),q(-1,2),Z]];
const pairs=Array.from({length:9},(_,t)=>[Math.floor(t/3),t%3]);
const M=pairs.map(([k,l])=>pairs.map(([i,j])=>plus(A[k][i],B[l][j])));
let recip=q(4);
for(let i=0;i<9;i++){
 if(M[i][i][0]!==0n)throw Error("diagonal");
 if(!M.some(r=>r[i][0]<0n))throw Error("no harm");
 if(cmp(sum(M.map(r=>r[i])),q(6)))throw Error("normalizer");
 for(let j=i+1;j<9;j++){let m=plus(M[i][j],M[j][i]);if(m[0]<=0n)throw Error("reciprocal");if(cmp(m,recip)<0n)recip=m;}
}
for(let i=0;i<9;i++){
 let seen=new Set([i]), queue=[i];
 while(queue.length){let k=queue.shift();for(let j=0;j<9;j++)if(!seen.has(j)&&M[j][k][0]<0n){seen.add(j);queue.push(j);}}
 if(seen.size!==9)throw Error("harm component");
}
let X=M.map(r=>r.slice()),rank=0;
for(let j=0;j<9;j++){
 let k=rank;while(k<9&&X[k][j][0]===0n)k++;
 if(k===9)continue;
 [X[rank],X[k]]=[X[k],X[rank]];
 let r=X[rank][j];X[rank]=X[rank].map(z=>div(z,r));
 for(let i=0;i<9;i++)if(i!==rank){let c=X[i][j];X[i]=X[i].map((z,l)=>minus(z,times(c,X[rank][l])));}
 rank++;
}
if(rank!==5)throw Error("rank");
const W=pairs.map(([a,b])=>pairs.map(([k,l])=>q(+(a===k) + +(b===l))));
let edgeChecks=0;
for(let s=0;s<9;s++){
 let [a,b]=pairs[s],actor=3*cyclic(a+1)+cyclic(b+1);
 let ra=[[a,q(2,3)],[cyclic(a-1),q(1,3)]],rb=[[b,q(5,6)],[cyclic(b-1),q(1,6)]];
 if(W[s][actor][0])throw Error("owner");
 for(let l=0;l<9;l++){
   let v=sum(ra.flatMap(([i,x])=>rb.map(([j,y])=>times(times(x,y),W[3*i+j][l]))));
   if(cmp(plus(times(q(1,4),M[l][actor]),times(q(3,4),v)),W[s][l]))throw Error("Bellman");
   if(l===actor&&v[0])throw Error("owner Wait");
   edgeChecks++;
 }
}
console.log(JSON.stringify({actors:9,rank,reciprocalMin:fmt(recip),closedHarm:true,triangleRawGrowth:[fmt(div(A[0][1],neg(A[1][0]))),fmt(div(B[0][1],neg(B[1][0])))],publicBellmanChecks:edgeChecks,status:"PASS"}));

