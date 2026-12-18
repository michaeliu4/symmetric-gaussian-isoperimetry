// Exact-rational audit of the 21 finite Bernstein rectangles in R61. It checks polynomial identities, not geometric sampling.
const result=(()=>{
const gcd=(a,b)=>{if(a<0n)a=-a;while(b){const c=a%b;a=b;b=c;} return a||1n;};
const rat=(a,b=1n)=>{if(b<0n){a=-a;b=-b;} const c=gcd(a,b);return[a/c,b/c]};
const from=x=>{const [v,z=""]=String(x).split(".");const neg=v.startsWith("-");return rat(BigInt(v+z),10n**BigInt(z.length));};
const plus=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
const neg=a=>[-a[0],a[1]];
const div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>rat(a[0]**BigInt(n),a[1]**BigInt(n));
const compare=(a,b)=>a[0]*b[1]-b[0]*a[1];
const approx=a=>Number(a[0]*10n**16n/a[1])/10**16;

const key=(x,y,r)=>x+","+y+","+r;
const digits=k=>k.split(",").map(Number);
const ad=(p,k,v)=>{const old=p.get(k);const u=old?plus(old,v):v;if(u[0])p.set(k,u);else p.delete(k);};
const mono=(x=0,y=0,r=0,c=1)=>new Map([[key(x,y,r),Array.isArray(c)?c:from(c)]]);
const C=c=>mono(0,0,0,c);
const add=(...ps)=>{const r=new Map;for(const p of ps)for(const[k,v]of p)ad(r,k,v);return r;};
const scale=(p,s)=>{const a=Array.isArray(s)?s:from(s), r=new Map;if(a[0])for(const[k,v]of p)ad(r,k,times(v,a));return r;};
const sub=(p,q)=>add(p,scale(q,-1));
const mul2=(p,q)=>{const o=new Map;const Q=[...q].map(([k,v])=>[...digits(k),v]);for(const[k,u]of p){const[x,y,r]=digits(k);for(const[a,b,c,v]of Q)ad(o,key(x+a,y+b,r+c),times(u,v));}return o;};
const mul=(...all)=>all.reduce(mul2,C(1));
const sq=p=>mul(p,p);
const Bin=(n,k)=>{if(k>n||k<0)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;};
const fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z;};
const X=mono(1,0,0),Y=mono(0,1,0),R=mono(0,0,1),RI=mono(0,0,-1), R5=mono(0,0,5,".03125");
const pressure=sub(R,scale(RI,2));
const q0=add(C(".5"),mono(0,0,-2));
const q1=scale(mul(RI,add(C(1),mul(sub(sq(R),C(4)),q0))),rat(1n,3n));
const c=from(".0279"), tau=times(c,from(".4")), d=from(".0366"), b=from(".02956"), a=from(".00874");
function polynomial(i,variant){
 let r,u;
 if(i===0){r=sub(R,mul(sub(R,C("1.2")),X));u=sub(r,mul(sub(r,C("1.2")),Y));}
 else if(i===1){r=add(R,mul(sub(C("3.55"),R),X));u=sub(R,mul(sub(R,C("1.2")),Y));}
 else if(i===2){r=add(R,mul(sub(C("3.55"),R),X));u=add(R,mul(sub(r,R),Y));}
 else{r=add(C("2.55"),X);u=add(C("2.55"),mul(X,Y));}
 const x=sub(r,R),r2=sq(r),s=sub(R,u),z=(i<2)?s:C(0),
  T=sub(r2,sq(R)),Tp=(i>0)?T:C(0),G=sub(r2,sq(u)),H=sub(u,pressure),D0=add(r,scale(RI,2));
 const p=from(".0028");
 const h=sub(scale(sq(Tp),p),scale(sq(z),d)),v=sub(C(a),scale(sq(z),b));
 let j=C("3.91");
 if(variant!=="upper")j=add(q0,mul(q1,x),scale(sq(x),".358"),scale(mul(x,sq(x)),i===0?".059":".048"),scale(sq(sq(x)),".112"));
 const CC=add(scale(sub(sq(s),C(".159")),c),mul(h,add(T,mul(pressure,s))),scale(mul(Tp,G),times(from(-4),p)),
  mul(v,H,sub(C(1),scale(mul(u,H),".5"))),
  scale(mul(sub(C(d),scale(H,times(b,from(".5")))),H,z,G),-1));
 const BB=add(C(tau),scale(mul(u,v),"-.5"),scale(mul(z,G),times(b,from(".5"))));
 const N=mul(sub(C(d),scale(H,b)),z,G);
 const F=mul(r,r2,sq(D0),R5);
 const GKC=sub(mul(sub(r,u),u,r,R5,add(sq(D0),mul(sub(r2,C(2)),x,j,D0))),
               mul(G,j,sub(scale(r,2),pressure),r2,R5));
 const t2=scale(r2,".5");
 let tpower=C(1), series=C(1);
 for(let j0=1;j0<=9;j0++){tpower=mul(tpower,t2);series=add(series,scale(tpower,rat(1n,fact(j0))));}
 const LC=scale(mul(u,sq(D0),R5,series),times(from(".002488"),from("1.2533")));
 const YC=add(mul(F,CC),scale(GKC,-1),LC);
 if(i<2)return sub(scale(mul(BB,YC),4),mul(F,sq(N)));
 if(i===2)return YC;
 return add(YC,mul(F,BB,sq(H)));
}
const zero=from(0);
const cache=new Map();
function bernTransform(n,l0,h0){
 const key=n+"|"+l0+"|"+h0;if(cache.has(key))return cache.get(key);
 const lo=from(l0), span=plus(from(h0),neg(lo));
 const table=Array.from({length:n+1},()=>Array.from({length:n+1},()=>zero));
 for(let i=0;i<=n;i++)for(let j=0;j<=n;j++)for(let t=0;t<=Math.min(i,j);t++){
  const b=rat(Bin(i,t)*Bin(j,t),Bin(n,t));
  table[i][j]=plus(table[i][j],times(times(b,pow(lo,j-t)),pow(span,t)));
 }
 cache.set(key,table);return table;
}
function expandR(p,m,n){
 const g=[...p].map(([k,v])=>[...digits(k),v]);
 if(g.some(([x,y,r])=>x>m||y>n||r<0)) throw Error("degree problem "+JSON.stringify(g.filter(([x,y,r])=>x>m||y>n||r<0).map(([x,y,r])=>[x,y,r])));
 const Cn=Math.max(...g.map(([, ,r])=>r));
 const out=Array.from({length:m+1},()=>Array.from({length:n+1},()=>Array.from({length:Cn+1},()=>zero)));
 const mid=from("1.937"),del=from(".006");
 const rt=Array.from({length:Cn+1},(_,r)=>Array.from({length:r+1},(_,k)=>times(times(rat(Bin(r,k)),pow(mid,r-k)),pow(del,k))));
 for(const [x,y,r,v]of g)for(let c=0;c<=r;c++)out[x][y][c]=plus(out[x][y][c],times(v,rt[r][c]));
 return {out,m,n,Cn};
}
function verify(ex,lo1,hi1,lo2,hi2){
 const {out,m,n,Cn}=ex, BX=bernTransform(m,lo1,hi1),BY=bernTransform(n,lo2,hi2);
 let minimum=null,ind;
 for(let k=0;k<=m;k++){
  const a=Array.from({length:n+1},()=>Array.from({length:Cn+1},()=>zero));
  for(let x=0;x<=m;x++)if(BX[k][x][0])for(let y=0;y<=n;y++)for(let c=0;c<=Cn;c++)if(out[x][y][c][0])a[y][c]=plus(a[y][c],times(BX[k][x],out[x][y][c]));
  for(let l=0;l<=n;l++){
   const b=Array.from({length:Cn+1},()=>zero);
   for(let y=0;y<=n;y++)if(BY[l][y][0])for(let c=0;c<=Cn;c++)if(a[y][c][0])b[c]=plus(b[c],times(BY[l][y],a[y][c]));
   let low=b[0];for(let c=1;c<=Cn;c++)low=plus(low,b[c][0]>0n?neg(b[c]):b[c]);
   if(!minimum||compare(low,minimum)<0n){minimum=low;ind=[k,l];}
  }
 }
 return {min:approx(minimum),positive:minimum[0]>0n,ind};
}
const A=[0,1],L=[0,".5"],U=[".5",1],I=[0,".25"],J=[".25",".5"],K=[".5",".75"],M=[".75",1];
const groups=[
 [0,"minus",24,8,[[L,L],[L,U],[U,L],[K,K],[K,M],[M,U]]],
 [1,"plus",22,8,[[I,A],[J,L],[J,U],[U,A]]],
 [1,"upper",22,8,[[A,A]]],
 [2,"plus",21,3,[[A,L],[L,U],[U,U]]],
 [2,"upper",21,3,[[L,A],[U,[0,".125"]],[U,[".125",".25"]],[U,J],[U,U]]],
 [3,"plus",21,3,[[A,A]]],
 [3,"upper",21,3,[[A,A]]]
];
const result=[];
for(const [i,v,m,n,rectangles] of groups){
 const p=polynomial(i,v);
 const f=expandR(p,m,n);
 for(const [r1,r2]of rectangles)result.push({i,v,m,n,r1,r2, ...verify(f,...r1,...r2)});
}
return result;
})();
if(result.length!==21||result.some(row=>!row.positive))throw Error('invalid coefficient audit');
console.log(JSON.stringify(result,null,2));
