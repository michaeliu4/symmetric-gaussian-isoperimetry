
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(v,d)=>{if(d!==undefined){if(d<0n){v=-v;d=-d;}const g=gcd(v,d);return [v/g,d/g];}const [a,b=""]=String(v).split(".");return q(BigInt(a+b),10n**BigInt(b.length));};
const z=q(0),one=q(1),ad=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mu=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],pw=(a,k)=>q(a[0]**BigInt(k),a[1]**BigInt(k)),fx=x=>Number(x[0])/Number(x[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const c=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
const num=x=>Array.isArray(x)?x:q(x);
const jet=(a,i=0,j=0,e=0)=>[[num(a),i,j,e]], add=(...a)=>a.flat(),sc=(x,a)=>x.map(([b,i,j,e])=>[mu(b,num(a)),i,j,e]);
const prod=(a,b)=>a.flatMap(([u,i,j,e])=>b.map(([v,k,l,f])=>{let w=e+f;return [mu(mu(u,v),q(2**Math.floor(w/2))),i+k,j+l+Math.floor(w/2),w%2];}));
const power=(a,n)=>n?prod(a,power(a,n-1)):jet(1);
const since=(x,a,u,v)=>x.map(([b,i,j,e])=>[mu(b,num(a)),i+u,j+v,e]);
const df=x=>x.flatMap(([a,i,j,e])=>[...(i?[[mu(a,q(i)),i-1,j,e]]:[]),[mu(a,q(-2*j-e)),i+1,j+1,e]]).filter(x=>x[0][0]!==0n);
const F=jet(1,0,0,1),L0=x=>add(since(df(x),1,-1,-1),x),L1=x=>add(since(df(df(x)),-1,2,1),since(df(x),-2,1,2)),L2=x=>add(since(df(x),1,2,1),since(df(x),-1,0,1),since(x,2,1,2)),L3=x=>since(x,1,0,1);
const Ap=add(jet(-.5,4,2,1),jet(.77,6,3,1),jet(.05,10,5,0));
const Bp=add(jet(.5,0,1,1),jet(-1.5,0,1),jet(.1),jet(.6,8,4));
const Dc=[add(L1(F),L0(Ap)),L2(add(F,jet(-1.5))),add(L3(add(F,jet(-1.5))),L0(Bp))];
const Ec=[L1(Ap),L2(Ap),add(L3(Ap),L1(Bp)),L2(Bp),L3(Bp)];
function subst(terms,plus,minus,rad){
 const n=2*(plus+minus), p=Array(n+1).fill(z);
 const normalized=new Map();
 for(const [a,i,j,e]of terms){const k=[i,j,e].join(",");normalized.set(k,ad(normalized.get(k)??z,a));}
 for(const [key,a]of normalized){if(a[0]===0n)continue;const [i,j,e]=key.split(",").map(Number);const u=plus-2*j-e, v=minus+2*j+e-i;
   if(u<0||v<0||i<0)throw new Error("invalid cleared exponent "+[i,j,e,u,v]);
   let b=mu(a,e?rad:one);
   b=i>=0?mu(b,q(2n**BigInt(i),1n)):b;
   for(let s=0;s<=u;s++)for(let t=0;t<=v;t++){const k=i+2*(s+t);if(k>n)throw Error("degree");p[k]=ad(p[k],mu(b,q((t%2?-1n:1n)*c(u,s)*c(v,t),1n)));}
 }
 return p;
}
function bern(co,l,h,n){const a=Array.from({length:n+1},(_,k)=>mu(pw(ad(h,neg(l)),k),co.slice(k).reduce((s,t,i)=>ad(s,mu(t,mu(q(c(i+k,k),1n),pw(l,i)))),z)));
return Array.from({length:n+1},(_,j)=>a.slice(0,j+1).reduce((s,w,k)=>ad(s,mu(w,q(c(j,k),c(n,k)))),z));}
function ode(row,theta){
 const out=Array.from({length:5},()=>[]);
 if(row===0){
 for(let i=0;i<=2;i++)out[i]=add(out[i],sc(Dc[i],q(1n,6n**BigInt(i))));
 if(theta)for(let i=0;i<=4;i++)out[i]=add(out[i],sc(Ec[i],q(1n,6n**BigInt(i))));
 }else{
 for(let i=0;i<=2;i++)out[2-i]=add(out[2-i],sc(Dc[i],q(6n**BigInt(2-i),1n)));
 if(theta)for(let i=0;i<=4;i++)out[4-i]=add(out[4-i],sc(Ec[i],q(6n**BigInt(4-i),400n)));
 }return out;
}
let results=[];
for(let row=0;row<2;row++)for(let th=0;th<2;th++){
 const terms=ode(row,th), aa=[];
 for(let k=0;k<5;k++){
 let min=null,zeros=new Set();
 for(const rr of [q("1.414213562373095"),q("1.414213562373096")]){
 const c=terms.map(t=>bern(subst(t,16,0,rr),q(BigInt(k),5n),q(BigInt(k+1),5n),32));
 for(let i=0;i<=4;i++)for(let j=0;j<=32;j++){let w=z;for(let u=0;u<=i;u++)w=ad(w,mu(c[u][j],q(c0(u,i),c0(u,4))));if(w[0]<0n)throw Error("negative ODE "+[row,th,k,i,j,fx(w)]);if(w[0]===0n)zeros.add(i+","+j);else if(min===null||cmp(w,min)<0n)min=w;}
 }
 aa.push([fx(min),[...zeros]]);
 }
 results.push([row,th,aa]);
}
function c0(u,i){return c(i,u);}
const X=jet(1,1), Ix=add(X,jet(.0445,2)), x2=power(X,2);
const I=s=>ad(s,mu(q(.0445),pw(s,2)));
const loC=[q(0),q(.09901),q(.19258)],hiC=[q(.09903),q(.19259),q(.35079)];
let transitions=[[q(.4),q(1),q(-.265),q(1.215),q(.2692)]];
const R0=transitions[0];
function test(s,l,u,h,m,k0){
 const H=add(jet(h),sc(add(X,jet(neg(s))),m)), K=add(jet(k0),sc(add(Ix,jet(neg(I(s)))),neg(pw(m,2))));
 const M=add(sc(prod(X,power(H,2)),div(one,q(.96))),jet(.1225,1),jet(.3185),sc(K,-1));
 const D=add(prod(add(jet(1),sc(x2,-1)),add(power(add(H,jet(-.000584)),2),jet(-.207025),sc(prod(X,add(K,jet(.00044))),-1))),jet(4),sc(F,-4));
 const T=add(jet(.013),sc(add(jet(.105),jet(.7,1)),div(q(.805),q(3.02))),sc(add(F,jet(-1)),-2.5),sc(F,neg(mu(q(4.033),q(.0597)))));
 const negAs=add(jet(.5,0,2,1),jet(-.77,2,3,1),jet(-.05,6,5,0)); // check signs
 const J=add(sc(prod(negAs,add(sc(Bp,-4),jet(-.12))),16),sc(power(M,2),-1));
 const ss=[[D,1,5,12],[add(D,sc(T,q(1n,78n))),1,5,12],[J,18,6,48]];
 const out=ss.map(([p,m,n,d])=>{let min=null;for(const rr of [q("1.414213562373095"),q("1.414213562373096")])for(const v of bern(subst(p,m,n,rr),l,u,d))if(min===null||cmp(v,min)<0n)min=v;return fx(min);});
 return out;
}
let h0=q(1.215), k0=q(.2692), s0=q(1);const tbody=[];
for(const [i,c0,m0]of [[2,.4,-.265],[1,.2,-.12],[0,0,0]]){
 const s=q(c0), w=q(m0);
 tbody.unshift(test(s0,loC[i],hiC[i],h0,w,k0));
 const deltaI=ad(I(s),neg(I(s0))); h0=ad(h0,mu(w,ad(s,neg(s0)))); k0=ad(k0,neg(mu(pw(w,2),deltaI))); s0=s;
}
console.log(JSON.stringify({results,tbody},null,2));
