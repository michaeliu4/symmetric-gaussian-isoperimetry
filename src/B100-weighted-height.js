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


const B=d(.15),slo=d(.9175),pi=d(1.77245385090),H=d(1.505);
const E3=x=>add(u,neg(x),div(pow(x,2),f(2)),neg(div(pow(x,3),f(6))));
let tblS=[];for(const [a,r] of [[.20,.243],[.25,.237],[.30,.228],[.35,.215],[.40,.195],[.45,.167],[.50,.129],[.55,.077]]){
 const a0=d(a),z=sub(u,times(B,a0)),D=div(z,pow(a0,2));
 const Y=times(sub(u,div(u,mul(f(12),D))), sub(sub(div(sub(u,div(d(5.6),pow(D,2))),f(6)),div(pow(B,4),times(f(2),z))),pow(div(a0,mul(f(6),pow(z,2))),2)));
 const d1=div(mul(d(.249),f(3,16),pi,E3(times(B,H))),pow(add(u,mul(d(.8),a0,H)),3));
 const R=mul(f(2),pow(slo,2),add(mul(d(.489),pi,Y),times(d(.0998083),d1)));
 if(!isgt(R,d(r)))throw Error("curvature bound"); tblS.push([a,r,num(R)]);
}
let bounds=[]; const vst=d(.151);for(const [x,target] of [[.50,.2229],[.55,.2160]]) {
 const y=d(x), den=pow(sub(y,vst),2); let l=vst, tot=z;
 for(const [t,r,v] of tblS){if(t>x)break;const rt=d(t);
 tot=plus(tot,div(times(d(r),sub(pow(sub(y,l),2),pow(sub(y,rt),2))),den));l=rt;}
 if(!isgt(tot,d(target)))throw Error("weighted height"); bounds.push([x,target,num(tot)]);
}
console.log(JSON.stringify({tblS,bounds},null,2));
