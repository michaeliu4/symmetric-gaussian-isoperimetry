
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
const g=pp("-.748",".833","1.839","-3.797","2.042"),L0=pp(".008","-.002","14.712","-37.970","24.504"),L1=pp(".008","14.958","-67.398","-39.257","721.926","-1570.296","1392.255","-451.282");
const sqdiv=p=>{for(let t=0;t<2;t++){let u=[neg(p[0])];for(const a of p.slice(1,-1))u.push(ad(u.at(-1),neg(a)));if(cmp(u.at(-1),p.at(-1))!==0n)throw Error("not divisible");p=u;}return p;};
const h=pp("1.373","-.065","-.225"),f=pp(".43",".11"),I=intl(add(pow(dt(h),2),pow(dt(f),2)));
I[0]=ad(ad(one,pw(val(f,one),2)),neg(ad(pw(val(h,one),2),val(I,one))));
const X=pp(0,1),X2=pp(0,0,1),p=pp(1,0,1),mx=pp(1,0,-1),gauge=sc(mt(pp(1,1),pow(pp(1,-1),2)),"-.0001"),H=add(pow(h,2),sc(pow(f,2),-1),mt(X,I)),DL=add(pp(4),mt(mx,H),gauge),QL=sqdiv(add(mt(p,DL,DL),pp(-32)));
const a=mu(q(7n,8n),pw(val(h,one),2)),DR=add(pp(0,4),mt(mx,[a,z,ad(one,neg(a))]),mt(X,gauge)),Ds=add(DR,pp(0,"-.0001")),Hp=add(pow(p,6),...g.map((v,i)=>sc(mt(pow(X2,i+2),pow(p,4-i)),v))),QR=sqdiv(add(mt(p,DR,DR),pp(0,0,-32))),Qs=add(mt(pow(p,13),Ds,Ds),sc(mt(X2,Hp,Hp),-32));
const R157={};
for(const [n,p,es,vs] of [
 ["L0",L0,[0,.75,.8,1],[.008,.016,.018]],["L1",L1,[0,.5,.75,1],[.007,.007,.089]],
 ["angular",add(sc(g,-1),pp("-.1")),[0,.5],[.118]],["DL",DL,[0,1],[4]],["QL",QL,[0,1],[.49]],
 ["D*",Ds,[1,3,null],[3.99,.026]],["QR",QR,[1,3,null],[8.57,.00068]],["Q*",Qs,[1,3,null],[13937,.00068]]
])R157[n]=vs.map((v,i)=>ck(minb(p,es[i],es[i+1],undefined,true),v,n));
const x0=q(".000009"),B=q(".06450"),D=q(".0742937409585"),D1=q(".0742937409586"),p0=q(".5497335779825"),cm=q(".56418958354775"),cp=q(".56418958354777");
const G=pp(B,"3.5165","-.4875","3.5"),M=pp(ad(cp,mu(B,x0)),neg(B),"-1.5"),L=pp(ad(p0,mu(D,ad(ad(B,mu(q(1.5),D)),mu(q(-3),x0)))),neg(B),"-1.5"),Y=add(pp("1.9999"),sc(mt(dt(G),M),-1)),Z=add(pp(cp),sc(L,-1));
const poslog=sc(add(mt(Z,pow(L,2)),sc(mt(pow(Z,2),L),"-.5"),sc(pow(Z,3),q(1n,3n))),div(q(3),cm)),neglog=sc(pp(z,...Array.from({length:6},(_,i)=>q(2n**BigInt(i+1),BigInt(i+1)))),div(q(-3),cp));
const W=add(mt(add(G,Y),add(mt(pow(L,3),add(sc(Y,".329"),sc(G,-3),sc(neglog,-1))),sc(poslog,-1))),mt(add(G,pp(1)),Y,pow(L,3)));
const endpoint=ad(ad(p0,ad(val(intl(G),D),neg(val(intl(G),x0)))),ad(mu(q(1.5),pw(x0,2)),neg(cp)));
const G128={};
for(const [n,p,k,l] of [["L",L,2,.54973],["zL",Z,2,.001386],["g",G,3,.0645],["y",Y,4,.015925],["g-y",add(G,sc(Y,-1)),4,.04857],["W",W,16,.00009548],["gPrime",dt(G),2,3.48]])G128[n]=ck(minb(p,0,D1,k),l,n);
G128.endpoint=ck(endpoint,".000000147","endpoint");G128.atx=fx(val(G,x0));if(cmp(val(G,x0),q(".064532"))>=0n)throw Error("x0");
const coeff=div(q(".614656"),q("1.00367"));const check=(budget,y,threshold)=>{
const c0=ad(q(".27"),neg(mu(q(".538"),q(budget)))),c1=ad(mu(q(".538"),coeff),mu(q("-.54"),q(y))),c2=ad(mu(q("-.538"),q(".307")),mu(q(".27"),pw(q(y),2)));
if(cmp(c2,z)<=0n)throw Error("leading");
return ck(ad(c0,neg(div(pw(c1,2),mu(q(4),c2)))),threshold,"G123");
};
const G123={half:check(.22254,.844,.0035),shifted:check(.22276,.8448,.0043)};
console.log(JSON.stringify({R157,G128,G123},null,2));
