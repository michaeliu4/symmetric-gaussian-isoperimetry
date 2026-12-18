// B100: elementary rational weighted-height bounds.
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



const fac=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
function moment(j,n){let x=d(3.1),out=z;for(let i=0;i<=n;i++) {
  const t=div(pow(x,5+j+2*i),f(fac(i)*BigInt(5+j+2*i)));
  out=plus(out,i%2?neg(t):t);
}return mul(f(8,3),out,div(u,d(1.77245385091)));}
const full=n=>Array.from({length:n/2},(_,i)=>f(2*i+5,2)).reduce(times,u);
const M0=moment(0,81),M2=moment(2,81),k=d(1.46),A=d(.152),t=d(.4),c=d(.15);
const charge=mul(pow(A,4),add(mul(d(.64),pow(k,2),pow(t,2),full(4)),mul(add(d(.20),times(d(.237),k)),pow(t,3),full(6)),mul(k,pow(c,3),f(1,2),pow(t,5),full(10)),mul(pow(c,4),f(1,4),pow(t,6),full(12))));
const price=times(d(.75),sub(times(d(.9908),M0),charge));
const gain=mul(sub(price,add(mul(f(2),d(.621),pow(A,2)),d(.700))),pow(d(1.6),2),d(1.2649));
const chord=mul(d(.567),f(3,16),d(1.77245385091),add(d(1.19),div(d(1.849),mul(pow(d(.95),2),d(.97467)))));
if (![isgt(M0,d(.99825107)),isgt(M2,d(2.47)),isgt(d(.001776),charge),
 isgt(d(.621),chord),isgt(gain,d(.038)),isgt(d(.95),pow(d(.97467),2)),
 isgt(d(1.6),pow(d(1.2649),2))].every(Boolean)) throw Error("short-radius coefficient sign");
console.log(JSON.stringify({M0:num(M0),M2:num(M2),charge:num(charge),price:num(price),chord:num(chord),gain:num(gain)},null,2));
