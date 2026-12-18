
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

const check=(p,l,h,n,threshold)=>ck(minb(p,l,h,n),threshold,"S98t sign");
const h=q("2.27"), hi=pw(h,2);
const A=sc(pp(100000000,96835679,85137761,168415850,-630492665,1831034570,-2857355478,2292923861,-748037677),q(1n,100000000n));
const D=add(A,sc(mt(pp(0,1),dt(A)),2));
const B=add(sc(A,hi),add(pp(1),sc(D,-1)).slice(1));
let T=[],p3=1n;
for(let i=0;i<=12;i++){p3*=BigInt(2*i+1);T.push(mu(pw(hi,i),q(1n,p3)));}
T[12]=mu(T[12],q("1.3"));
const W=add(sc(mt(D,B),4),sc(pow(add(sc(A,".341"),sc(T,".9791")),2),neg(hi)));
const short=[check(A,0,1,24,1),check(D,0,1,24,1),Array.from({length:4},(_,i)=>check(W,i/4,(i+1)/4,24,".01154"))];
const Y=pp(0,0,div(one,pw(q("19.3"),2))),I=add(pp(1),sc(Y,2)),C=add(pp(3),sc(pow(pp("-.3332",1),2),q(-1n,9n)));
const Z=add(sc(mt(I,add(I,sc(mt(C,Y),-1))),pw(q(".3332"),2)),sc(mt(Y,add(pp(1),sc(Y,-1)),pow(C,2)),-1));
const long=Array.from({length:13},(_,i)=>check(Z,(i+1)/4,(i+2)/4,12,".0001218"));

const ppPiLo=q("3.1415926535897932384626433832795028"),ppPiHi=q("3.1415926535897932384626433832795029");
function isq(x){if(x<2n)return x;let w=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let t=(w+x/w)>>1n;if(t>=w)return w;w=t;}}
const scale=10n**38n;
const root=(p)=>isq(scale**2n*p[0]/(2n*p[1]));
const pl=q(root(ppPiLo),scale),ph=q(root(ppPiHi)+1n,scale);
const rr=q("3.1753412"),s2=div(pw(rr,2),q(2));
if(cmp(ad(pw(rr,2),neg(mu(q(".341"),rr))),q(9))<0n)throw Error("pressure round");
let term=one,pos=term,alt=term;
for(let i=1;i<=75;i++){term=div(mu(term,s2),q(i));pos=ad(pos,term);alt=ad(alt,mu(term,q(BigInt((i%2)?-1:1),BigInt(2*i+1))));}
const next=div(mu(term,s2),q(76)),alpha=div(next,q(153));
const baseLo=ad(pl,neg(mu(rr,ad(alt,alpha)))),baseHi=ad(ph,neg(mu(rr,alt)));
const J0=[mu(pos,baseLo),mu(ad(pos,mu(q(2),next)),baseHi)];
const J=[J0,[ad(one,neg(mu(rr,J0[1]))),ad(one,neg(mu(rr,J0[0])))]];
for(let i=0;i<=7;i++)J.push([ad(mu(q(i+1),J[i][0]),neg(mu(rr,J[i+1][1]))),ad(mu(q(i+1),J[i][1]),neg(mu(rr,J[i+1][0])))]);
const Tq=pp(0,div(one,rr)),IP=pow(add(pp(1),Tq),9);
const q0=add(...[135,630,1125,920,297].map((a,i)=>sc(pow(Tq,i),a)));
const QP=sc(mt(pow(add(pp(1),Tq),3),pp(0,0,1),q0),q(1n,270n));
const integr=p=>[0,1].map(y=>p.reduce((a,k,i)=>ad(a,mu(k,J[i][y])),z));
const Ir=integr(IP),Qr=integr(QP);
for(const [a,l,h]of [[Ir,".78418154",".78418155"],[Qr,".12660333",".12660334"]])
 if(cmp(a[0],q(l))<=0n||cmp(a[1],q(h))>=0n)throw Error("bad bracket");
const cc=ad(ad(q(3),neg(div(q(9),pw(rr,2)))),div(ad(div(one,q("1.2701")),neg(Ir[0])),Qr[0]));
if(cmp(cc,q("2.133"))>=0n)throw Error("cap");
console.log(JSON.stringify({short,long,Ir:Ir.map(x=>Number(x[0]*10n**16n/x[1])/1e16),Qr:Qr.map(x=>Number(x[0]*10n**16n/x[1])/1e16),C:Number(cc[0]*10n**12n/cc[1])/1e12},null,2));
