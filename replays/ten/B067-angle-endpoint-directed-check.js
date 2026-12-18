
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(v,d)=>{if(d!==undefined){if(d<0n){v=-v;d=-d;}const g=gcd(v,d);return [v/g,d/g];}const [a,b=""]=String(v).split(".");return q(BigInt(a+b),10n**BigInt(b.length));};
const z=q(0),one=q(1),ad=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mu=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],pw=(a,k)=>q(a[0]**BigInt(k),a[1]**BigInt(k)),fx=x=>Number(x[0])/Number(x[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const c=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};


const P=(c,i=0,j=0)=>[[q(c),i,j]],plus=(...ps)=>ps.flat(),scale=(p,c)=>p.map(([a,i,j])=>[mu(a,q(c)),i,j]);
const mm=(x,y)=>x.flatMap(([a,i,j])=>y.map(([b,k,l])=>[mu(a,b),i+k,j+l])),prod=(...p)=>p.reduce(mm,P(1)),r=P(1,1,0),b=P(1,0,1),loR=q("3.17213"),hiR=q("3.17214"),lob=q(".3332"),hib=q(".341");
function bd(x,k,n,i,l,h){
let v=z;for(let j=0;j<=Math.min(k,i);j++)v=ad(v,prodq(q(c(k,j)*c(i,j),c(n,j)),pw(l,k-j),pw(ad(h,neg(l)),j)));return v;
}
const prodq=(...x)=>x.reduce(mu,one);
const den=plus(prod(r,r),scale(prod(b,r),-1),P(1)),U=plus(r,P("-.76")),V=plus(P(1),scale(plus(r,scale(b,-1)),".76")),C=P("2.133");
const F=[];
for(const t of [".159","2.09"]){
const positive=scale(prod(den,den,plus(C,scale(prod(b,P(t)),-2))),".0378");
const negative=plus(prod(U,U,plus(C,prod(b,b))),scale(prod(b,U,V),-2),prod(P(t),b,plus(prod(V,V),scale(prod(U,U),-3))));
const poly=plus(positive,scale(negative,-1));let m=null;
for(let i=0;i<=4;i++)for(let j=0;j<=3;j++){
let f=z;for(const [a,k,l] of poly)f=ad(f,prodq(a,bd(null,k,4,i,loR,hiR),bd(null,l,3,j,lob,hib)));
if(m===null||cmp(f,m)<0n)m=f;}
if(cmp(m,z)<=0n)throw Error("angular endpoint failed");
F.push({z:t,min:fx(m),exact:m.map(String)});
}console.log(JSON.stringify(F,null,2));
