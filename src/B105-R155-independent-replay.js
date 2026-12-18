// B105: independent rational replay of R155's scalar checkpoints.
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
const b0=c(.15),Y=c(.5413),l=c(1.091),PiLo=c(3.14159265358),PiHi=c(3.14159265360);
const low=cv(star(sub(c(.979),Y),add(f(1,6),star(b0,sl(PiLo),f(1,8))),exneg(c(.1995),11)),sq(add(u,star(b0,plus(u,Y),c(.375),c(1.33)))));
function rb(T,Y,p){return add(sx(cv(star(c(.62),sub(times(two,Y),u)),T)),times(b0,sx(star(l,add(c(1.29),star(c(.175),c(2.148)),cv(add(c(.130),times(c(.175),p)),T))))),star(sq(b0),Y,l));}
const a=c(.081195),A=star(c(.62),c(.0826)),B=star(sq(b0),l,c(.300)),den=sub(u,star(sq(b0),Y,l));
const T0=cv(sq(add(sx(A),sx(B))),sq(den)),Tn=cv(add(A,sl(times(A,B))),sq(den));
const xlo=cv(u,star(add(u,f(413,45000)),add(sx(add(u,cv(sq(b0),f(180)))),cv(b0,star(two,sl(f(45)))))));
const G=c(.897),piU=sx(PiHi);
const Aj=add(star(f(1,2),add(cv(piU,star(f(4),G,sl(G))),neg(cv(c(.1),times(two,sq(G)))),cv(star(c(.005),f(3),piU),star(f(8),sq(G),sl(G))))),cv(star(c(.373),exneg(c(4.5),30)),f(3)));
const M=[[sl(div(PiLo,two)),sx(div(PiHi,two))],[u,u]];for(let i=2;i<=16;i++)M[i]=M[i-2].map(x=>times(f(i-1),x));
let J=z;
for(let i=0;i<=12;i++)J=plus(J,star(f(1,3),cv(pow(c(-.9),i),f(fac[i])),add(M[i+3][i%2?0:1],times(c(.8),M[i+4][i%2?0:1]))));
const q0=add(star(c(.235),b0,l,c(.101)),star(c(.641),b0,add(star(l,c(.101)),c(.008))),star(c(.323),c(.101)),star(c(.555),Y,b0,sx(star(l,c(.101),f(1,8)))));
const q1=star(c(.641),b0,c(1.057),c(.101));
const q2=star(add(star(c(.235),b0,l),star(c(.641),b0,l),c(.323)),c(.072));
const upper=add(q0,cv(sq(q1),star(f(4),q2)));
const norm=cv(sub(u,times(b0,a)),times(two,add(u,star(f(3),a))));
const tests=[["exterior lower",low,.0575,true],["T bootstrap 1",rb(c(.11),c(.544),c(.012)),.983,false],["T bootstrap 2",rb(c(.101),Y,c(.008)),.996,false],["T constant",T0,.10006,false],["T negative coefficient",Tn,.07254,true],["x/b lower",xlo,.979,true],["A average",Aj,.235,false],["J average",J,.323,false],["tail normal",norm,.397,true],["upper",upper,.054,false]];
for(const [name,v,t,lo] of tests)if(lo?!isgt(v,c(t)):!isgt(c(t),v))throw Error(name);
console.log(JSON.stringify([...tests.map(([name,v])=>[name,num(v)]),["reverse polynomial",num(q0),num(q1),num(q2)]],null,2));
