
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

const trunc=p=>{while(p.length>1&&p.at(-1)[0]===0n)p.pop();return p;};
const sub=(a,b)=>ad(a,neg(b));
const sqdiv=p=>{
 p=trunc(p);
 for(let j=0;j<2;j++){const u=[neg(p[0])];for(const a of p.slice(1,-1))u.push(sub(u.at(-1),a));
 if(cmp(u.at(-1),p.at(-1))!==0n)throw Error("not divisible");p=u;}
 return p;
};
const Q=pp(7,6,7), l=q(8n,23n), R=pp(-1,0,1),T2=pp(0,0,1);
const rows=[];
for(const isHigh of [true,false])for(const A of [".99","1.01"]){
 const N=isHigh?pp(7,1):pp(8),D=isHigh?pp(0,8):pp(1,7);
 const num=add(
   sc(add(sc(mt(add(Q,pp(-10,-10)),D),4),sc(mt(R,N,Q),-1)),A),
   sc(mt(Q,R,add(mt(T2,D),sc(N,-1))),neg(l))
 );
 const F=trunc(add(sqdiv(num),mt(Q,D,pp(".94","-.01",".986"))));
 if(F.length!==6)throw Error("degree");
 let t=isHigh?F.map((_,i)=>F.slice(i).reduce((x,y,j)=>ad(x,mu(y,q(c(i+j,i),1n))),z)):
 F.map((_,i)=>F.slice(0,6-i).reduce((x,y,j)=>ad(x,mu(y,q(c(5-j,i),1n))),z));
 const row=isHigh?(A===".99"?[10,6,226,332,169,35]:[10,4,224,332,169,35]):(A===".99"?[10,24,231,340,184,30]:[10,28,241,351,190,31]);
 for(let i=0;i<6;i++) if(cmp(t[i],q(row[i]))<0n)throw Error("coefficient "+i+":"+t[i]);
 rows.push({high:isHigh,A,t:t.map(fx)});
}
console.log(JSON.stringify(rows,null,2));