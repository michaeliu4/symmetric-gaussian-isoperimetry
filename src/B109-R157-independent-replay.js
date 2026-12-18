// B109: independent rational checks for the amended R157 comparison.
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


const b=c(.1033),yy=c(.64),T=c(.2352),L=c(1.061),bA=c(.1111),yA=c(.575),TA=c(.16),LA=c(1.091),piL=c(3.14159265358),piU=c(3.14159265360);
const jA=add(star(c(1.29),TA),star(c(.175),add(star(c(2.148),TA),c(.012))),c(.130));
const zA=add(sx(cv(star(c(.62),c(.15)),TA)),star(bA,sx(cv(star(LA,jA),TA))),star(sq(bA),yA,LA));
const NA=add(cv(add(star(f(4,3),TA),star(c(.15),c(.356))),c(1.8125)),cv(sq(add(TA,star(bA,sx(star(c(.356),c(1.89),f(1,2)))))),c(.986)));
const upperA=add(star(c(.147),TA),star(bA,add(star(c(.222),LA,TA),star(c(.225),c(.356)),cv(add(c(.201),c(.356)),f(8)))));
const lowerA=cv(star(sub(c(.987),yA),add(f(1,6),star(bA,sl(piL),f(1,8))),exneg(times(c(1.33),bA),9)),sq(add(u,star(bA,plus(u,yA),c(.375),c(1.33)))));
const AA=add(star(c(1.18),T),star(c(.118),add(star(c(2.104),T),c(.0062))),c(.022));
const tr=add(sx(cv(c(.62),c(.84))),star(b,sx(cv(star(L,AA),T))),star(sq(b),c(.669),L));
const aa=star(c(.62),c(.28)),bb=star(sq(b),L,AA),dd=sub(u,star(sq(b),c(.669),L));
const tt=cv(sq(add(sx(aa),sx(bb))),sq(dd)), ts=cv(add(aa,sl(star(aa,bb))),sq(dd));
const f1=c(.136),aea=times(b,yy),m3=c(3.323);
const expo=sub(times(c(1.33),b),cv(star(aea,m3),star(f(3),add(u,cv(star(c(.75),aea,f(6)),m3)))));
const f1Lo=cv(exneg(expo,9),star(f(6),sq(add(u,star(c(.75),aea,c(1.33))))));
const av=cv(star(f(15,144),sl(piL),exneg(times(c(1.806),b),9)),pow(add(u,star(c(.75),c(1.806),b)),4));
const diag=cv(star(f(1,8),sl(piL),exneg(cv(star(two,b),sl(piL)),9)),add(u,cv(star(two,b),sl(piL))));
const lwr=star(c(.35),add(star(c(.989),f1),star(c(.10),sub(c(.176),star(c(.13),c(.35))))));
const C=add(f1,star(b,c(.572),L));
const t0=add(star(C,T),star(b,add(star(c(.35),c(.0062)),cv(c(.283),f(8)))));
const t1=star(c(.35),b,c(1.043),T),t2=star(C,c(.20));
const upr=add(t0,cv(sq(t1),star(f(4),t2)));
const g=c(.497),w=c(2.4),W=star(c(.84),sub(star(two,yy),u));
const P1=add(cv(u,yy),c(.00165)),P2=sub(u,star(sq(b),sub(add(yy,star(c(8.061),W)),c(.36)))),P3=add(yy,W,c(.109));
const out=cv(add(P3,neg(star(add(times(two,w),g),P2)),star(add(sq(w),star(two,g,w)),P1)),star(g,sq(w)));
const tests=[["local T bootstrap",zA,1,false],["local N",NA,.201,false],["local upper",upperA,.045,false],["local lower",lowerA,.057,true],["T bootstrap main",tr,1,false],["T constant",tt,.23430,false],["T drop",ts,.2032,true],["F(1) lower",f1Lo,.13674,true],["positive derivative term",av,.090,true],["diagonal derivative",diag,.176,true],["amended lower",lwr,.05164,true],["amended upper",upr,.05111,false],["dimension score",out,2.988,false]];
for(const [name,v,t,lo] of tests)if(lo?!isgt(v,c(t)):!isgt(c(t),v))throw Error(name);
console.log(JSON.stringify(tests.map(([name,v])=>[name,num(v)]),null,2));
