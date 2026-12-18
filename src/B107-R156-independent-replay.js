// B107: independent rational checkpoints for R156.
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





const c=x=>d(x), two=f(2);
const cv=(a,b)=>div(a,b),sq=a=>pow(a,2),star=(...a)=>mul(...a);
function rt(x){let l=z,r=isgt(x,u)?x:u; for(let i=0;i<72;i++){const m=div(plus(l,r),two);if(isgt(sq(m),x))r=m;else l=m;}return[l,r];}
function sx(x){return rt(x)[1];}function sl(x){return rt(x)[0];}
const fac=[1n];for(let j=1n;j<=40n;j++)fac.push(fac.at(-1)*j);
function exneg(x,n){let y=z;for(let i=0;i<=n;i++){const m=div(pow(x,i),f(fac[i]));y=plus(y,i%2?neg(m):m);}return y;}

const b=c(.108),y=c(.627),l=c(1.064),Plo=c(3.14159265358),Phi=c(3.14159265360),k=c(.217),r0=c(.0065);
const JJ=add(star(c(1.205),k),star(c(.123),add(star(c(2.108),k),r0)),c(.022));
const A=star(c(.62),c(.254)),B=star(sq(b),l,JJ),den=sub(u,star(sq(b),y,l));
const boot=add(sx(cv(A,k)),star(b,sx(cv(star(l,JJ),k))),star(sq(b),y,l));
const tc=cv(sq(add(sx(A),sx(B))),sq(den)),tn=cv(add(A,sl(times(A,B))),sq(den));
const N=add(cv(add(star(f(4,3),k),star(c(.15),c(.464))),c(1.8125)),cv(sq(add(k,star(b,sx(star(c(.464),c(1.89),f(1,2)))))),c(.987)));
const qv=add(c(.147),star(b,add(star(c(.222),l),star(c(.350),l))));
const R0=add(star(qv,k),star(b,add(star(c(.350),r0),cv(c(.283),f(8)))));
const R1=star(c(.350),b,c(1.044),k),R2=star(qv,c(.185));
const upper=add(R0,cv(sq(R1),star(f(4),R2)));
const lower=cv(star(sub(c(.989),y),add(f(1,6),star(b,sl(Plo),f(1,8))),exneg(sub(star(b,c(1.33)),c(.05)),9)),sq(add(u,star(b,plus(u,y),c(.375),c(1.33)))));
const tail=sub(cv(star(f(3),sl(div(Plo,two))),sx(f(10))),times(b,c(.3)));
const FM=cv(add(f(1,2),neg(star(c(.1),f(3,8),sl(Plo))),c(.005)),f(3));
const xlo=cv(u,star(add(u,cv(c(.413),f(86))),add(sx(add(u,cv(sq(b),f(344)))),cv(b,star(two,sl(f(86)))))));
const tests=[["bootstrap",boot,1,false],["T intercept",tc,.21667,false],["T slope",tn,.18616,true],["N",N,.283,false],["reference lower",lower,.05310,true],["reverse upper",upper,.05074,false],["tail",tail,1.156,true],["F(1)",FM,.147,false],["x/b",xlo,.989,true]];
for(const [name,v,t,lo] of tests)if(lo?!isgt(v,c(t)):!isgt(c(t),v))throw Error(name);
console.log(JSON.stringify([...tests.map(([name,v])=>[name,num(v)]),["reverse polynomial",num(R0),num(R1),num(R2)]],null,2));
