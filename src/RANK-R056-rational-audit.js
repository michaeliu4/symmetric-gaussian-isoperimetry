// Optional exact check of the R56 quartic and two-pole certificates.
const r=(()=>{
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
const key=(x,r)=>x+","+r;
const ad=(p,k,v)=>{const t=p.get(k);const u=t?plus(t,v):v;if(u[0])p.set(k,u);else p.delete(k);};
const mono=(x=0,r=0,c=1)=>new Map([[key(x,r),from(c)]]);
const C=c=>mono(0,0,c);
const X=mono(1,0),R=mono(0,1),RI=mono(0,-1);
const add=(...ps)=>{const r=new Map;for(const p of ps)for(const [k,v] of p)ad(r,k,v);return r;};
const scale=(p,s)=>{let a=Array.isArray(s)?s:from(s);const r=new Map;if(a[0])for(const [k,v]of p)ad(r,k,times(v,a));return r;};
const sub=(p,q)=>add(p,scale(q,-1));
const mul2=(p,q)=>{const o=new Map;const Q=[...q].map(([k,v])=>[...k.split(",").map(Number),v]);for(const[k,u]of p){const[x,r]=k.split(",").map(Number);for(const[y,s,v]of Q)ad(o,key(x+y,r+s),times(u,v));}return o;};
const mul=(...all)=>all.reduce(mul2,C(1));
const sq=p=>mul2(p,p);
const shift=(p,i,j)=>new Map([...p].map(([k,v])=>{const[x,r]=k.split(",").map(Number);return[key(x+i,r+j),v];}));
const Bin=(n,k)=>{if(k>n||k<0)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;};
function exactMinimum(p,L,H,mExpected){
 const arr=[...p].map(([k,v])=>[...k.split(",").map(Number),v]);
 const m=Math.max(...arr.map(([x])=>x)),nr=Math.max(...arr.map(([,r])=>r));
 if(arr.some(([x,r])=>x<0||r<0))throw new Error("negative degree");
 const l=from(L),h=from(H),w=plus(h,neg(l)),rc=from("1.949"),rw=from(".007");
 const rx=Array.from({length:m+1},(_,i)=>Array.from({length:nr+1},(_,j)=>[0n,1n]));
 for(const [x,r,z] of arr)for(let p=0;p<=x;p++){
  const a=times(times(times(z,rat(Bin(x,p))),pow(l,x-p)),pow(w,p));
  if(!a[0])continue;
  for(let j=0;j<=r;j++){
   const b=times(times(times(a,rat(Bin(r,j))),pow(rc,r-j)),pow(rw,j));
   rx[p][j]=plus(rx[p][j],b);
  }
 }
 const mins=[];
 for(let i=0;i<=m;i++){
   let coeff=Array.from({length:nr+1},()=>[0n,1n]);
   for(let u=0;u<=i;u++){
     const z=rat(Bin(i,u),Bin(m,u));
     for(let j=0;j<=nr;j++)coeff[j]=plus(coeff[j],times(z,rx[u][j]));
   }
   let low=coeff[0];
   for(let j=1;j<=nr;j++){const a=coeff[j];low=plus(low,a[0]>0n?neg(a):a)}
   mins.push(low);
 }
 const mn=mins.reduce((a,b)=>compare(a,b)<0n?a:b);
 return {m,mExpected,min:approx(mn),bounds:mins.map(approx),positive:mn[0]>0n};
}

const sqC=z=>times(z,z);
const Q=add(C(".3388"),mono(2,0,"-.040875"),mono(4,0,".0048085"),mono(6,0,"-.0002086"));
const Q1=add(C(".3388"),mono(2,0,"-.122625"),mono(4,0,".0240425"),mono(6,0,"-.0014602"));
const la=from(".386"),l=from("3.177"),k=from("1.677");
const ou=[];
const y=from("2.64");
let qcap=from(0);for(const[k,v]of Q){const[x,r]=k.split(",").map(Number);qcap=plus(qcap,times(v,pow(y,x)));}
function posPow(p,at){
 const q=[];
 for(const [k,v] of p){const [x,r]=k.split(",").map(Number);if(r)throw Error("unexpected");for(let j=0;j<=x;j++){const n=times(times(v,pow(at,x-j)),rat(Bin(x,j)));q[j]=plus(q[j]??from(0),n);}}
 return q.map(approx);
}
for(const b of [".870",".884"]){
 const r0=div(from(b),from("2.4099"));
 const make=(Q,Q1)=>{
  const A=add(scale(C(1),times(from(2),r0)),Q1);
  const B=mul(X,add(C(1),scale(Q,from(b))));
  const CP=add(scale(C(1),plus(r0,neg(times(la,from(".053"))))),scale(Q1,-1),mul(sq(X),Q));
  const D0=sub(scale(mul(A,CP),4),sq(B));
  const S=sub(B,scale(A,div(times(from(2),k),l)));
  const D1=sub(scale(mul(add(A,scale(C(1),times(la,sqC(l)))),add(CP,scale(C(1),times(la,sqC(k))))),4),sq(add(B,scale(C(1),times(from(2),times(la,times(l,k)))))));
  return {A,B,CP,D0,S,D1};
 };
 const {D0,S,D1}=make(Q,Q1),tail=make(scale(C(1),qcap),scale(C(1),qcap));
 ou.push({b,min:[
 exactMinimum(D0,0,".89",14).min,exactMinimum(S,".89","2.64",7).min,
 ...[[".89","1.3"],["1.3","1.8"],["1.8","2.2"],["2.2","2.64"]].map(([l,h])=>exactMinimum(D1,l,h,14).min),
 Math.min(...posPow(tail.S,y)),Math.min(...posPow(tail.D1,y))
 ]});
}
const c=from(".2179"),b=from(".870"),g=add(C("2"),X,mono(2,0,-12)),h=add(C("3"),mono(1,0,-6)),y1=sub(X,sq(X));
const g2=add(sq(X),scale(y1,div(from(4),times(b,b))));
const poly=sub(sq(g),mul(sq(h),g2));
const quartic=posPow(poly,c).map((x,i)=>i%2?-x:x);
return {ou,quartic};
})();
if(r.ou.some(x=>x.min.some(y=>y<=0))||r.quartic.some(y=>y<=0)) throw Error('coefficient sign');
console.log(JSON.stringify(r,null,2));
