// B100: correlated real-angle double contact through .55.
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

const V=mono(u,1),v2=pm(V,V),v4=pm(v2,v2);
const coeff=(i,k,n,a,b)=>{let val=z;for(let j=0;j<=Math.min(i,k);j++)val=plus(val,mul(f(choose(i,j)*choose(k,j),choose(n,j)),pow(a,i-j),pow(sub(b,a),j)));return val};
const res=(P,I,n=6)=>{const [a,b]=I.map(d);let m=f(100);for(let k=0;k<=n;k++){let v=z;for(const[ij,p]of Object.entries(P))v=plus(v,times(p,coeff(+ij.split(",")[0],k,n,a,b)));if(isgt(m,v))m=v}return num(m)};
const ca=[[0,.5],[.5,.65],[.65,.72],[.72,.78],[.78,.85],[.85,1]],cn=[0,.65,.75,.80,.825,.85,.875,.90,.925,.95,.98,1].map(x=>{const X=d(x);let y=Math.floor(1e7*Math.sqrt(1-x*x));while(isgt(plus(pow(f(y,1e7),2),pow(X,2)),u))y--;return [x,y/1e7]});
let A1=ca.map(()=>100),N1=cn.slice(1).map(()=>100);
const D0=f(4),D1=d(4.00680625),B0=d(1.384),B1=d(1.415);
for(const k of [z,d(1.690625)]){
 const Ts=[sub(sub(D0,k),d(.19)),plus(sub(D1,k),d(.19))],Us=[mul(B0,sub(D0,times(f(2),k))),mul(B1,sub(D1,times(f(2),k)))],Zs=[mul(d(1.9175),k),times(f(2),k)];
 for(const T of Ts)for(const U of Us)for(const Z of Zs){
  const A=pk(sc(pm(V,pk(mono(d(6)),sc(v2,d(-35)),sc(v4,d(35)))),neg(U)),sc(pm(v2,pk(mono(d(2)),sc(v2,d(-9)),sc(v4,d(8)))),times(f(-12),Z)));
  const N=pm(V,pk(sc(pk(sc(v2,d(4)),mono(d(-3))),times(f(2),T)),sc(pm(V,pk(mono(d(2)),sc(v2,d(-19)),sc(v4,d(20)))),neg(U)),sc(pk(mono(d(3)),sc(v2,d(-19)),sc(v4,d(18))),times(f(-2),Z))));
  A1=A1.map((v,i)=>Math.min(v,res(pk(mono(d(15.70)),sc(A,f(-1))),ca[i])));
  N1=N1.map((v,i)=>{let [l,y0]=cn[i].map(d),[r,y1]=cn[i+1].map(d),m=div(sub(y1,y0),sub(r,l)),j=sub(y0,times(m,l));return Math.min(v,res(pk(sc(pk(mono(j),sc(V,m)),d(17.6)),sc(N,f(-1))),[cn[i][0],cn[i+1][0]]));});
 }
}
if([...A1,...N1].some(x=>x<=0))throw Error("coefficient failure");
console.log(JSON.stringify({A1,N1},null,2));