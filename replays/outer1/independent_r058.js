// New R058 reconstruction from formulas, reusing R060 rational polynomial engine.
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
 const l=from(L),h=from(H),w=plus(h,neg(l)),rc=from("1.961"),rw=from(".006");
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
const jm=add(j0,scale(X,rat(-1n,6n)),mono(2,0,".25"));
const jp=add(j0,mono(1,0,".146"),mono(2,0,".35"),mono(3,0,".05"),mono(4,0,".10"));
const c=from(".059"),p=from(".00245");
function prepare(sign,j){
 const r=add(R,scale(X,sign)), L=add(r,scale(RI,2)), mu=sub(R,scale(RI,2)), Rc=mono(0,4,".0625");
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
const cases=[];
const put=(label,pol,l,h)=>{const row=exactMinimum(pol,l,h);if(!row.positive)throw Error(label+" "+JSON.stringify(row));cases.push({label,l,h,...row});};
{
 const {r,a,b,c1}=prepare(-1,jm),Y=sub(r,C("1.28"));
 put("lower discriminant",shift(sub(mul(X,a,c1),sq(b)),-2,0),0,".51");
 put("lower slope",sub(b,mul(a,Y)),".51",".687");
 put("lower endpoint",add(mul(a,sq(Y)),scale(mul(b,Y),-2),mul(X,c1)),".51",".687");
}
{
 const {a,b,c1}=prepare(1,jp);
 put("upper discriminant",shift(sub(mul(X,a,c1),sq(b)),-2,0),0,"1.405");
}
{
 const {a,b,c1}=prepare(1,C("2.70"));
 put("upper endpoint slope",sub(scale(mul(X,a),".826"),b),0,"1.405");
 const pol=sub(c1,scale(b,".826"));
 for(const [l,h] of [[0,".7025"],[".7025","1.405"]])put("upper endpoint value",pol,l,h);
}
console.log(JSON.stringify(cases,null,2));
