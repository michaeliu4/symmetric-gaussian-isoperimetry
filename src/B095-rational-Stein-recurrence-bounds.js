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

const X=mono(u,1),ONE=mono(u),BASE=pk(X,ONE);
const scale=(P,a)=>sc(P,d(a)), minus=(A,B)=>pk(A,sc(B,f(-1)));
const power=(P,n)=>pm(...new Array(n).fill(P));
const der=P=>Object.fromEntries(Object.entries(P).filter(([k])=>+k.split(",")[0]>0).map(([k,v])=>{const i=+k.split(",")[0];return [(i-1)+",0",times(f(i),v)];}));
function deg(P){return Math.max(0,...Object.entries(P).filter(([k,v])=>v[0]).map(([k])=>+k.split(",")[0]))}
function at1(P){return Object.values(P).reduce(plus,z)}
function divXminus1(P){let n=deg(P),v=z,ans={};for(let i=n;i>0;i--){v=plus(v,P[i+",0"]??z);ans[(i-1)+",0"]=v;}if(plus(v,P["0,0"]??z)[0])throw Error("exact division failed");return ans}
function coeff(i,k,n,a,b){let val=z;for(let j=0;j<=Math.min(i,k);j++)val=plus(val,mul(f(choose(i,j)*choose(k,j),choose(n,j)),pow(a,i-j),pow(sub(b,a),j)));return val}
function proof(P,r=1.016){let n=deg(P),m=null;
 for(let k=0;k<=n;k++){let v=z;for(const [s,p]of Object.entries(P)) if(p[0])v=plus(v,times(p,coeff(+s.split(",")[0],k,n,u,d(r))));if(m===null||isgt(m,v))m=v;}
 if(!isgt(m,z))throw Error("coefficient failure "+num(m));return num(m);}
const N=[X],F=[];
for(let i=0;i<=5;i++){
 const den=2*i+1;
 const G=minus(pm(BASE,der(N[i])),sc(N[i],f(den)));
 F.push(G);
 if(i<5){const c=div(at1(G),f(2n**BigInt(den+1)));const D=minus(G,sc(power(BASE,den+1),c));N.push(pm(X,divXminus1(D)));}
}
const bounds=[];
for(const [i,C,D] of [[1,.126,.033],[2,.016,.05],[3,.05,1.25],[4,.25,2.5]]){
 bounds.push([i, ...[1,-1].map(s=>proof(pk(scale(power(BASE,2*i+1),C),sc(N[i],f(s))))),
    ...[1,-1].map(s=>proof(pk(scale(power(BASE,2*i+2),D),sc(F[i],f(s)))))]);
}
bounds.push(["T2 lower",proof(minus(N[2],scale(power(BASE,5),.014)))]);
const den=pm(power(BASE,2),pk(ONE,power(X,2)));
const df=minus(pm(sc(X,f(2)),den),pm(power(X,2),der(den)));
const fvals=[-1,1].map(sign=>{const val=pk(scale(pm(den,den),.01),sc(df,f(sign)));return proof(val)});bounds.push(["f prime",...fvals]);
let ratio=z;
for(const [key,a]of Object.entries(F[5])){let v=div([abs(a[0]),a[1]],f(choose(12,+key.split(",")[0])));if(isgt(v,ratio))ratio=v;}
if(isgt(ratio,f(5)))throw Error("T5 global");
console.log(JSON.stringify({bounds,T5:ratio.map(String)},null,2));