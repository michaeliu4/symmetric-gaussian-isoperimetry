
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(v,d)=>{if(d!==undefined){if(d<0n){v=-v;d=-d;}const g=gcd(v,d);return [v/g,d/g];}const [a,b=""]=String(v).split(".");return q(BigInt(a+b),10n**BigInt(b.length));};
const z=q(0),one=q(1),ad=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mu=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],pw=(a,k)=>q(a[0]**BigInt(k),a[1]**BigInt(k)),fx=x=>Number(x[0])/Number(x[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const c=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};

const pp=(...p)=>p.map(v=>Array.isArray(v)?v:q(v)), add=(...ps)=>Array.from({length:Math.max(...ps.map(p=>p.length))},(_,i)=>ps.reduce((a,p)=>ad(a,p[i]??z),z)), sc=(p,k)=>p.map(x=>mu(x,Array.isArray(k)?k:q(k))), mt=(...p)=>p.reduce((a,b)=>{let x=Array(a.length+b.length-1).fill(z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)x[i+j]=ad(x[i+j],mu(a[i],b[j]));return x},[one]),pow=(p,n)=>mt(...Array(n).fill(p)),dt=p=>p.slice(1).map((v,i)=>mu(v,q(i+1))),intl=p=>[z,...p.map((v,i)=>div(v,q(i+1)))],val=(p,t)=>p.reduceRight((a,x)=>ad(x,mu(a,t)),z),min=xs=>xs.reduce((a,b)=>cmp(a,b)<0n?a:b);
const trim=p=>{while(p.length>1&&p.at(-1)[0]===0n)p.pop();return p;};
const minb=(p,l,r,n=undefined,raw=false)=>{
p=trim(p);n??=p.length-1;l=Array.isArray(l)?l:q(l);
if(r===null)return min(p.map((_,i)=>p.slice(i).reduce((a,pc,k)=>ad(a,mu(pc,mu(q(c(i+k,i),1n),pw(l,k)))),z)));
r=Array.isArray(r)?r:q(r);
const H=Array.from({length:n+1},(_,k)=>mu(pw(ad(r,neg(l)),k),p.slice(k).reduce((s,t,i)=>ad(s,mu(t,mu(q(c(i+k,k),1n),pw(l,i)))),z)));
return min(Array.from({length:n+1},(_,j)=>{
const b=H.slice(0,j+1).reduce((s,w,k)=>ad(s,mu(w,q(c(j,k),c(n,k)))),z);return raw?mu(b,q(c(n,j),1n)):b;
}));
};
const ck=(v,l,n)=>{if(cmp(v,q(l))<0n)throw Error(n+": "+v);return fx(v)};

const tt=pp(0,1),tt2=pp(0,0,1),tt4=pp(0,0,0,0,1),w=q(".981"),ep=q(".019"),r=q(7n,8n),z99=q(".0465"),om=pp(1,0,-1),om2=pow(om,2),h=pp(".1",0,0,-1);

const extent=q(".465"), out=[];
for(const [C0,e0,eta0,u0,u1] of [[q(7),q(".28"),q(-7n,8n),".057",".088"],[q(8),q(".28"),q(-7n,8n),".052",".096"],[q(1357n,400n),q(".13"),q(2),".046",".021"]]){
 const C=C0,e=e0,eta=eta0;
 const L=add(pp(ad(one,neg(r))),sc(tt2,-2),sc(om,mu(q(-2),ep)),sc(mt(tt2,om2),mu(q(2),C)));
 const Q=add(pp(mu(q(3),w)),sc(add(pp(mu(q(-3),z99)),sc(tt2,2)),C));
 const J=sc(mt(tt2,Q),4);
 const B=mt(tt,add(pp(mu(q(2),w)),sc(add(sc(tt2,ad(q(3),neg(div(eta,q(2))))),sc(tt4,-2)),C),sc(tt,e)));
 const D=add(mt(add(pp(w),sc(add(sc(tt2,3),pp(neg(z99))),C)),om),mt(J,tt2));
 const P0=add(mt(L,D),sc(mt(pow(B,2),om),-1));
 const F=add(P0,sc(mt(tt,h,D),mu(q(2),C)));
 const E=[add(Q,sc(J,-1)),sc(tt,mu(q(2),C)),pp(mu(q(5),C))];
 const R0=add(pp(e),sc(tt,mu(q(2),C))),R1=mu(C,ad(one,div(eta,q(2))));
 const Dy=mt(D,h);
 const P1=[
 mt(F,E[0]),
 add(mt(F,E[1]),sc(mt(Dy,pow(R0,2)),-1)),
 add(mt(F,E[2]),sc(mt(Dy,R0),mu(q(-2),R1))),
 sc(Dy,neg(pw(R1,2)))];
 const pmin=minb(P0,0,extent,12);
 let m=null;
 for(let i=0;i<=16;i++)for(let j=0;j<=3;j++){
 let b=z;
 for(let n=0;n<=j;n++)for(let k=0;k<=Math.min(i,P1[n].length-1);k++){
  b=ad(b,mu(P1[n][k],mu(pw(extent,k+n),q(c(i,k)*c(j,n),c(16,k)*c(3,n)))));
 }
 if(m===null||cmp(b,m)<0n)m=b;
 }
 if(cmp(pmin,q(u0))<0n||cmp(m,q(u1))<0n)throw Error("R167 sign");
 out.push({C:fx(C),P0:fx(pmin),P1:fx(m)});
}
console.log(JSON.stringify(out,null,2));