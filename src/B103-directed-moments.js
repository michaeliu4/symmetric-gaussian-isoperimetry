// B103: rational Gaussian moments for the near-unit angular reserve.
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




const fc=[1n];for(let i=1n;i<=81n;i++)fc.push(fc.at(-1)*i);
function M(n,t,N){const x=d(t);let ans=z;for(let m=0;m<=N;m++){const term=div(pow(x,2*m+5+n),f(fc[m]*BigInt(2*m+5+n)));ans=plus(ans,m%2?neg(term):term);}return mul(f(8,3),ans);}
const piLo=d(1.77245385090),piHi=d(1.77245385091);
const I=(n,t=2.95)=>[div(M(n,t,65),piHi),div(M(n,t,64),piLo)];
const ip=(i,j)=>[plus(i[0],j[0]),plus(i[1],j[1])];
const im=(i,x)=>isgt(x,z)?[times(i[0],x),times(i[1],x)]:[times(i[1],x),times(i[0],x)];
const isum=(...i)=>i.reduce(ip,[z,z]), ineg=i=>im(i,f(-1));
let out=[]; 
const X=d(.152),r=d(.492),A=d(.15),clip=d(2.54);
for(const [iv,K] of [[0,1.46],[2,1.79]]){
  const k=d(K),kk=pow(k,2), mk=j=>I(iv+j);
  const L10=im(isum(im(mk(3),A),im(mk(1),neg(k))),d(.91)), L11=isum(im(mk(2),k),im(mk(4),neg(A)));
  const A2=[sub(sub(times(d(3.2),k),d(.64)),kk),neg(add(d(.25),div(k,f(3)))),sub(div(A,f(3)),pow(A,2))].map((c,i)=>im(mk(2+2*i),c));
  const A4=[mul(d(-.64),kk),neg(add(d(.20),times(d(.237),k))),add(div(A,f(5)),mul(k,A,f(1,4))),neg(mul(k,pow(A,3),f(1,2))),neg(mul(pow(A,4),f(1,4)))].map((c,i)=>im(mk(4+2*i),c));
  const hinge=isum(mk(1),ineg(I(iv+1,2.54)),im(isum(mk(0),ineg(I(iv,2.54))),neg(clip)));
  const cK=mul(d(.4),div(u,pow(r,3)),pow(add(u,div(pow(sub(k,d(.8)),2),mul(d(3.2),k))),2));
  const Q=isum(im(mk(2),sub(times(d(1.6),k),d(1.28))),im(mk(4),times(sub(times(d(1.024),k),times(d(1.28),kk)),pow(X,2))),
      im(isum(mk(4),im(I(iv+4,1.75),d(-.435))),f(-1,4)),
      im(isum(mk(6),im(I(iv+6,1.75),d(-.435))),mul(f(-1,4),kk,pow(X,2))),im(hinge,neg(cK)));
  const mom=[im(mk(0),d(.9908)),im(L10,mul(X,A)),im(L11,mul(X,A)),im(isum(...A2),pow(X,2)),im(isum(...A4),pow(X,4)),im(Q,mul(X,r))];
  const target=(iv===0?[.98704,-.03154,.05332,-.01184,-.01017,.00786]:[2.43993,-.11076,.22016,-.21874,-.05898,-.01508]).map(d);
  if(!mom.every((x,i)=>isgt(x[0],target[i])))throw Error("entropy sign");
  const a=isum(L10,L11), a1=isum(im(mk(3),d(-.1365)),im(mk(4),d(.15)),im(L11,d(.45)));
  if(!iv) {
    if(!isgt(a[0],d(.9558))||!isgt(a1[0],d(1.69))) throw Error("scaled linear");
    const d2=isum(A2[0],im(A2[1],d(1.56)),im(A2[2],d(3*.78**2)));
    if(!isgt(d(-3.15),d2[1]))throw Error("scaled quadratic");
    for(const q of [.78,1]){const dt=isum(im(A4[0],f(2)),im(A4[1],times(f(3),d(q))),im(A4[2],times(f(4),pow(d(q),2))));
       if(!isgt(div(d(-16.4),d(.78)),dt[1]))throw Error("scaled quartic");
    }
  }
  out.push([iv,mom.map(i=>i.map(num)),a.map(num),a1.map(num)]);
}
console.log(JSON.stringify(out));

const sqrtUp=(x)=>{let l=z,r=x; if(!isgt(x,u))r=u; for(let i=0;i<70;i++){let m=div(plus(l,r),f(2));if(isgt(pow(m,2),x))r=m;else l=m;}return r;};
function J(c,d0,t){let T=div(f(1,2),times(c,t)),sum=z;for(let i=0;i<=60;i++){
  const m=div(pow(times(d0,T),i),f(fc[i]*BigInt((5+2*i)*(7+2*i))));
  sum=plus(sum,i%2?neg(m):m);
}
return mul(pow(T,2),sqrtUp(T),sum);
}
let C=[];for(const [a,hi] of [[.78,.3745],[1,.316]]){
  const w=d(a),up=mul(d(.567),add(mul(d(1.19),J(d(.082),u,w)),mul(d(1.849),J(d(.11),d(.95),w))));
  if(!isgt(d(hi),up))throw Error("chord upper");C.push([a,num(up)]);
}
console.log(JSON.stringify(C));
