// New R055 formula reconstruction using R060 rational arithmetic engine; exact R subdivision.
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
 const l=from(L),h=from(H),w=plus(h,neg(l)),rc=RC,rw=RW;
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
const c=from(".065"),p=from(".002");
const jm=add(C(".5"),mono(0,-2),scale(X,rat(-1n,6n)),mono(2,0,".25"));
const jp=add(C(".75"),mono(1,0,".14"),mono(2,0,".28"),mono(3,0,".14"));
let RC=from("1.983"),RW=from(".017");
function prepare(sign,j){
 const r=add(R,scale(X,sign)), L=add(r,scale(RI,2)), mu=sub(R,scale(RI,2)), Rc=mono(0,sign<0?4:3,sign<0?".0625":".125");
 const F=scale(mul(sq(r),sq(L),Rc),2);
 const D=sign>0?p:from(0);
 const T0=mul(X,add(r,R));
 const fa0=add(scale(mul(sq(L),Rc),2),scale(mul(sub(sq(r),C(2)),X,j,L,Rc),2*sign));
 const fb0=scale(mul(r,j,sub(scale(r,2),mu),Rc),2);
 const fk1=add(scale(fa0,".5"),scale(fb0,-1),scale(F,"-.007"),scale(mul(F,T0),times(from(4),D)));
 const a=add(scale(F,c),scale(fa0,".5"),fk1);
 const b=add(scale(mul(F,X),times(from(sign),c)),mul(r,fk1),scale(mul(F,mu,sq(T0)),times(from("-.5"),D)));
 const c1=mul(F,X,add(scale(C(1),c),scale(mul(X,sq(add(r,R)),L),D)));
 return {r,L,mu,F,a,b,c1,T0};
}
function scaledX(pol,L){
 let out=C(0);
 for(const [key0,v] of pol){const [ex,er]=key0.split(",").map(Number);let powL=C(1);for(let j=0;j<ex;j++)powL=mul(powL,L);out=add(out,scale(mul(mono(ex,er),powL),v));}
 return out;
}
const results=[];
for(const [sign,j,eta,label] of [[-1,jm,".38","minus"],[1,jp,".89","plus"],[1,C("1.88"),".83","upper"]]){
 const {a,b,c1}=prepare(sign,j);
 const pair=[sub(scale(mul(X,a),eta),b),sub(c1,scale(b,eta))];
 for(let ii=0;ii<2;ii++){
  let pol=pair[ii],hi="1.14";
  if(sign<0){pol=scaledX(pol,sub(R,C("1.35")));hi=1;}
  const rows=[];
  for(const center of ["1.97025","1.97875","1.98725","1.99575"]){RC=from(center);RW=from(".00425");const z=exactMinimum(pol,0,hi);if(!z.positive)throw Error(label+" "+ii+" "+center+" "+JSON.stringify(z));rows.push(z.min);}
  results.push({label,column:ii+1,min:Math.min(...rows),rows});
 }
}
console.log(JSON.stringify(results,null,2));
