// Exact-rational audits of the finite polynomial signs for G54a and S56. No geometric sampling.
const poles=(()=>{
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
const Q=add(C(".307"),mono(2,0,"-.0478"),mono(4,0,".00976"),mono(6,0,"-.0007555"));
const Q1=add(C(".307"),mono(2,0,"-.1434"),mono(4,0,".0488"),mono(6,0,"-.0052885"));
const la=from(".25"),l=from("3.062"),k=from("1.162"),b=from(".896"),r0=from(".3484");
const y=from("2.4");
let qcap=from(0);for(const[k,v]of Q){const[x,r]=k.split(",").map(Number);qcap=plus(qcap,times(v,pow(y,x)));}
const make=(Q,Q1)=>{
 const A=add(scale(C(1),times(from(2),r0)),Q1);
 const B=mul(X,add(C(1),scale(Q,b)));
 const CP=add(scale(C(1),plus(r0,neg(times(la,from(".159"))))),scale(Q1,-1),mul(sq(X),Q));
 const D0=sub(scale(mul(A,CP),4),sq(B));
 const S=sub(B,scale(A,div(times(from(2),k),l)));
 const D1=sub(scale(mul(add(A,scale(C(1),times(la,sqC(l)))),add(CP,scale(C(1),times(la,sqC(k))))),4),sq(add(B,scale(C(1),times(from(2),times(la,times(l,k)))))));
 return {D0,S,D1};
};
const {D0,S,D1}=make(Q,Q1),tail=make(scale(C(1),qcap),scale(C(1),qcap));
function posPow(p,at){
 const q=[];
 for(const [k,v] of p){const [x,r]=k.split(",").map(Number);if(r)throw Error("unexpected");for(let j=0;j<=x;j++){const n=times(times(v,pow(at,x-j)),rat(Bin(x,j)));q[j]=plus(q[j]??from(0),n);}}
 return q.map(approx);
}
return [exactMinimum(D0,0,".60",14).min, exactMinimum(S,".60","2.4",7).min,
 ...[[".60",1],[1,"1.5"],["1.5","1.85"],["1.85","2.15"],["2.15","2.4"]].map(([l,h])=>exactMinimum(D1,l,h,14).min),
 Math.min(...posPow(tail.S,y)),Math.min(...posPow(tail.D1,y))];
})();
const cost=(()=>{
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
 const l=from(L),h=from(H),w=plus(h,neg(l)),rc=from("1.9255"),rw=from(".0065");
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
const j0=add(C(".5"),mono(0,-2));
const j1=scale(shift(add(C(1),mul(sub(sq(R),C(4)),j0)),0,-1),rat(1n,3n));
const jm=add(j0,scale(mul(j1,X),-1),mono(2,0,".357"),mono(3,0,"-.059"),mono(4,0,".114"));
const jp=add(j0,mul(j1,X),mono(2,0,".357"),mono(3,0,".044"),mono(4,0,".107"));
const d=from(".0165"),tau=from(".014"),e=div(times(d,d),times(from(4),tau)),c=from(".044"),p=from(".00275");
const u0=C("1.22"),Z=sub(R,u0);
const cases=[];
function prepare(sign,j){
 const r=add(R,scale(X,sign)), L=add(r,scale(RI,2)), mu=sub(R,scale(RI,2)), Rc=mono(0,5,".03125");
 const F=scale(mul(sq(r),sq(L),Rc),2);
 const D=sign>0?p:from(0);
 const T0=mul(X,add(r,R));
 const fa0=add(scale(mul(sq(L),Rc),2),scale(mul(sub(sq(r),C(2)),X,j,L,Rc),2*sign));
 const fb0=scale(mul(r,j,sub(scale(r,2),mu),Rc),2);
 const fk1=add(scale(fa0,".5"),scale(fb0,-1),scale(mul(F,T0),times(from(4),D)));
 const a=add(scale(F,c),scale(fa0,".5"),fk1);
 const b=add(scale(mul(F,X),times(from(sign),c)),mul(r,fk1),scale(mul(F,mu,sq(T0)),times(from("-.5"),D)));
 const c1=mul(F,X,add(scale(C(1),c),scale(mul(X,sq(add(r,R)),L),D)));
 return {r,L,mu,F,a,b,c1,T0};
}
const put=(label,poly,L,H,m)=>{const row=exactMinimum(poly,L,H,m);cases.push({label,interval:[L,H],...row});};
{
 const {r,F,a,b,c1}=prepare(-1,jm);const Y=sub(r,u0), gX=scale(mul(X,add(R,scale(RI,4),scale(X,-1))),d);
 const J1=sub(scale(add(R,scale(RI,4),scale(X,-1),scale(Z,-1)),d),scale(mul(Y,sq(add(r,u0))),e));
 const ap=add(a,mul(F,add(gX,scale(C(1),times(from(-4),d)),scale(mul(J1,X),"2.7"))));
 const K=sub(gX,scale(C(1),times(from(4),d)));
 const A=scale(mul(X,K),2);
 const B=scale(mul(J1,sq(X)),".8775");
 const D=scale(mul(RI,X,sub(scale(R,2),X)),times(from(2),d));
 const bp=sub(b,scale(mul(F,add(A,B,D)),".5"));
 const cp=add(c1,mul(F,add(mul(X,K),D)));
 put("lower discriminant",shift(sub(mul(X,ap,cp),sq(bp)),-2,0),0,".54",16);
 put("lower slope",sub(bp,mul(ap,Y)),".54",".712",9);
 put("lower end",add(mul(ap,sq(Y)),scale(mul(bp,Y),-2),mul(X,cp)),".54",".712",10);
}
for(const [tag,j]of [["plus",jp],["3.29",C("3.29")]]){
 const {r,F,a,b,c1,T0}=prepare(1,j);
 if(tag==="plus")put("upper discriminant",shift(sub(mul(X,a,c1),sq(b)),-2,0),0,"1.531",16);
 else{
  put("upper 3.29 slope",sub(scale(mul(X,a),".815"),b),0,"1.531",8);
  const p=sub(c1,scale(b,".815"));
  put("upper 3.29 endpoint 1",p,0,"1.2",9);
  put("upper 3.29 endpoint 2",p,"1.2","1.531",9);
 }
 function gf(z){return sub(scale(mul(z,add(R,scale(RI,4),scale(z,-1))),d),scale(sq(sub(sq(r),sq(sub(R,z)))),e));}
 const M0=add(a,mul(F,sub(gf(C(0)),scale(C(1),times(from(4),d)))));
 const MZ=add(a,mul(F,sub(gf(Z),scale(C(1),times(from(4),d)))));
 const N=add(b,scale(mul(X,a),-1),scale(mul(F,T0,RI),d));
 const O=mul(X,add(mul(X,a),scale(b,-2),c1));
 let v=sub(mul(M0,Z),scale(N,2));put(tag+" M0",v,0,"1.531",tag==="plus"?9:8);
 v=sub(mul(MZ,Z),scale(N,2));if(tag==="plus"){
  put(tag+" MZ left",v,0,".7655",9);put(tag+" MZ right",v,".7655","1.531",9);
 }else {put(tag+" MZ left",v,0,".7655",8);put(tag+" MZ right",v,".7655","1.531",8);}
 v=sub(O,scale(mul(Z,N),".5"));if(tag==="plus"){
  v=shift(v,-1,0);put(tag+" O left",v,0,".7655",9);put(tag+" O right",v,".7655","1.531",9);
 }else {put(tag+" O left",v,0,".7655",10);put(tag+" O right",v,".7655","1.531",10);}
}
return cases;
})();
if(poles.some(x=>x<=0)||cost.some(x=>!x.positive)) throw Error('unexpected sign');
console.log(JSON.stringify({poles,cost},null,2));
