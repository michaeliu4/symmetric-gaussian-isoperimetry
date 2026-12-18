// Exact rational V107 audit: angular polynomial and five endpoint tests.
const abs=x=>x<0n?-x:x;
function gcd(x,y){x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x}
function f(a,b=1n){a=BigInt(a);b=BigInt(b);let c=gcd(a,b);if(b<0n)c=-c;return[a/c,b/c]}
function d(x){let [a,b=""]=String(x).split(".");return f(BigInt(a+b),10n**BigInt(b.length))}
const plus=([a,b],[c,d])=>f(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>plus(a,neg(b)),times=([a,b],[c,d])=>f(a*c,b*d),div=([a,b],[c,d])=>f(a*d,b*c),pow=([a,b],i)=>f(a**BigInt(i),b**BigInt(i));
const z=f(0),u=f(1),isgt=(a,b)=>sub(a,b)[0]>0n,num=([a,b])=>Number(a*10n**15n/b)/1e15;
const add=(...a)=>a.reduce(plus,z),mul=(...a)=>a.reduce(times,u);
const choose=(n,k)=>k<0||k>n?0n:Array.from({length:k},(_,i)=>i).reduce((b,i)=>b*BigInt(n-i)/BigInt(i+1),1n);
const mono=(a,i=0,j=0)=>a[0]?{[i+","+j]:a}:{};
const pk=(...a)=>{let r={};for(const v of a)for(const [k,b] of Object.entries(v))r[k]=plus(r[k]??z,b);return r};
const sc=(a,x)=>Object.fromEntries(Object.entries(a).map(([k,v])=>[k,times(v,x)]));
function pm(...a){return a.reduce((v,w)=>{let r={};for(const [ij,b] of Object.entries(v))for(const[kl,c]of Object.entries(w)){
 let[i,j]=ij.split(",").map(Number),[k,l]=kl.split(",").map(Number),n=(i+k)+","+(j+l);
 r[n]=plus(r[n]??z,times(b,c))}return r},mono(u))}
const P=[.00191724,0,0,.319923,-.213282,-.06445856,.1232296,-.02275008,-.01706256,.00758336].map(d);
const rows=[[0,.1,0,0],[.1,.2,0,0],[.2,.28,0,0],[.28,.40,-.28/.25,4],[.40,.53,-.28/.25,4],[.53,.7,1,0],[.7,1,1,0]];
const coeff=(i,k,a,b)=>{let v=z;for(let j=0;j<=Math.min(i,k);j++)v=plus(v,mul(f(choose(i,j)*choose(k,j),choose(9,j)),pow(a,i-j),pow(sub(b,a),j)));return v};
let out=[];
for(const [a,b,c0,c1] of rows){
  const J=P.slice();const h0=c0<0?f(-28,25):d(c0); 
  J[0]=sub(J[0],add(d(.000616),times(d(.003),h0)));
  J[1]=sub(J[1],add(d(.008),times(d(.62),d(.00602)),times(d(.003),d(c1))));
  J[3]=sub(J[3],times(d(1.781),d(.066)));
  let m=f(10);
  for(let j=0;j<=9;j++){
   let v=z;for(let i=0;i<=9;i++)v=plus(v,times(J[i],coeff(i,j,d(a),d(b))));
   if(isgt(m,v))m=v;
  }
  if(!isgt(m,z))throw Error("negative Kato margin: "+a+" "+b+" "+num(m));
  out.push([a,b,num(m)]);
}
console.log(JSON.stringify(out,null,2));