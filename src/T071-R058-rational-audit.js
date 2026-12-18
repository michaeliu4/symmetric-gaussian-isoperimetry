// Optional rational arithmetic check of T71 and Rank R58 certificates.
const kernel=(()=>{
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
 const mid=from("0"),del=from("0");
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

const r=mono(1,0,0),y=mono(0,1,0),t=sq(r),v=mul(sub(r,C("1.4")),y),u=sub(r,v),G=sub(t,sq(u));
const f=add(C(".005"),scale(sq(sub(t,C(5))),".0005")),fp=scale(sub(t,C(5)),".001");
const Z=b=>mul(sub(t,C(3)),sub(sub(t,C(3)),scale(r,b)));
const J=scale(add(scale(r,2),C("2.23")),rat(1n,3n));
const x=add(scale(sub(sq(J),t),".5"),scale(add(sq(sub(r,C("2.23"))),sq(sub(r,C("2.206")))),".06"));
const exp=add(C(1),scale(x,-1),scale(sq(x),".5"),scale(mul(x,sq(x)),rat(-1n,6n)));
const J0=add(C(".78"),scale(sq(sub(C(2),r)),".30"));
const jl=sub(scale(mul(add(J,C("1.345")),sq(J),exp),".5"),mul(r,t,J0));
const Rpoly=mul(r,sub(scale(r,2),C(".870")));
const chord=(l,a,h,b)=>add(C(a),scale(sub(r,C(l)),div(plus(from(b),neg(from(a))),plus(from(h),neg(from(l))))));
const B0=add(r,C("1.36")),B1=add(r,C("1.345")),J1=chord("3.20","1.541","3.70","3.26"),J2=chord("3.70","3.26","4.10","7.59");
function poly(beta,i){
 const B2=i===0?sq(B0):sq(B1),j=[J0,J1,J2][i], z=Z(beta);
 const p=add(scale(C(1),".018"),mul(sub(sub(t,C(5)),scale(u,".870")),f),scale(mul(G,fp),-2));
 return add(mul(t,B2,add(mul(G,p),scale(sq(sub(u,C("2.15"))),".080"))),scale(mul(B2,u,v),-1),
          mul(j,v,sub(mul(add(r,u),Rpoly),mul(u,z))));
}
const input=[
 [0,".870","1.4","1.74",0,1,4],
 [0,".848","1.73","2.15",0,1,4],
 [0,".848","2.15","3.2",0,1,6],
 [0,".848","3.2","4.1",0,1,6],
 [1,".848","3.2","3.7",0,1,4],
 [2,".848","3.7","4.1",0,".5",4],
 [2,".848","3.7","4.1",".5",1,4]
];
function columnMin(p,m,n,rl,rh,yl,yh){
 const {out}=expandR(p,m,n);
 const rx=bernTransform(m,rl,rh),ry=bernTransform(n,yl,yh);
 const mn=[];
 for(let iy=0;iy<=n;iy++){
   let mm;
   for(let ix=0;ix<=m;ix++){
     let v=from(0);
     for(let i=0;i<=m;i++)for(let j=0;j<=n;j++)if(out[i][j][0][0]&&rx[ix][i][0]&&ry[iy][j][0])v=plus(v,times(out[i][j][0],times(rx[ix][i],ry[iy][j])));
     if(!mm||compare(v,mm)<0n)mm=v;
   }
   mn.push(mm);
 }
 return {nonnegative:mn.every(q=>q[0]>=0),mins:mn.map(approx)};
}
const table=input.map(([i,beta,rl,rh,yl,yh,n])=>({i,beta,rl,rh,yl,yh,n,...columnMin(poly(beta,i),12,n,rl,rh,yl,yh)}));
return {table, lower:[
  columnMin(jl,9,0,"1.4","2.23",0,1),
  columnMin(jl,9,0,"2.23","4.1",0,1)
], z:[".848",".870"].map(b=>columnMin(sub(scale(Rpoly,2),Z(b)),4,0,"1.4","3.2",0,1))};
})();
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

const Q=add(C(".321"),mono(2,0,"-.04165"),mono(4,0,".00505")),Q1=add(C(".321"),mono(2,0,"-.12495"),mono(4,0,".02525"));
const la=from(".225"),l=from("3.793"),k=from("1.693");
const ou=[];
for(const b of [".848",".870"]){
 const r0=div(from(b),from("2.433"));
 const A=add(scale(C(1),times(from(2),r0)),Q1);
 const B=mul(X,add(C(1),scale(Q,from(b))));
 const CP=add(scale(C(1),plus(r0,neg(times(la,from(".100"))))),scale(Q1,-1),mul(sq(X),Q));
 const D0=sub(scale(mul(A,CP),4),sq(B));
 const S=sub(B,scale(A,div(times(from(2),k),l)));
 const D1=sub(scale(mul(add(A,scale(C(1),times(la,sqC(l)))),add(CP,scale(C(1),times(la,sqC(k))))),4),sq(add(B,scale(C(1),times(from(2),times(la,times(l,k)))))));
 function sqC(z){return times(z,z);}
 const coeffs=Array.from({length:11},()=>from(0)); const at=from("2.3");
 for(const [key,v] of D1){const [x,r]=key.split(",").map(Number); if(r) throw Error("r not zero");for(let j=0;j<=x;j++)coeffs[j]=plus(coeffs[j],times(times(v,pow(at,x-j)),rat(Bin(x,j))));}
 ou.push({b,min:[
 exactMinimum(D0,0,".75",10).min,exactMinimum(S,".75","5.2",5).min,
 exactMinimum(D1,".75","1.47",10).min,exactMinimum(D1,"1.47","2.3",10).min,Math.min(...coeffs.map(approx))
 ]});
}
return ou;
})();
if([...kernel.table,...kernel.lower,...kernel.z].some(z=>!z.nonnegative)||poles.some(z=>z.min.some(v=>v<=0)))throw Error('certificate not positive');
console.log(JSON.stringify({kernel,poles},null,2));
