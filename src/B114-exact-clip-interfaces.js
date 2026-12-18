// B114: rational small-radius clip costs and the pointwise threshold switch.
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

const s=mono(u,1),one=mono(u),s2=pm(s,s);
const HL=pk(mono(c("1.28")),sc(s,c("-.155")),sc(s2,c("-.235")));
const HH=pk(mono(c("1.28")),sc(s,c("-.335")),sc(s2,c(".025125")));
const Q=pm(...new Array(3).fill(pk(one,sc(s,c("-.15")))));
function coef(i,k,n,a,b){let v=z;for(let j=0;j<=Math.min(i,k);j++)v=plus(v,star(f(choose(i,j)*choose(k,j),choose(n,j)),pow(a,i-j),pow(sub(b,a),j)));return v;}
function bound(P,a,b){a=c(a);b=c(b);let n=Math.max(...Object.keys(P).map(k=>+k.split(",")[0]));let m;
for(let i=0;i<=n;i++){let x=z;for(const [key,p] of Object.entries(P))x=plus(x,times(p,coef(+key.split(",")[0],i,n,a,b)));if(m===undefined||isgt(m,x))m=x;}
return m;}
const cuts=[
 [".0381","0",".35",HL],[ ".0381",".35",".70",HL],[ ".0381","0",".70",HH],
 [".0352",".70",".86",HL],[ ".0352",".70",".86",HH],
 [".03477",".86","1",HL],[ ".03477",".86","1",HH],
 [".03477","1","1.5",HH],[ ".03477","1.5","2",HH],[ ".03477","2","2.5",HH]];
const vals=cuts.map(([k,a,b,H])=>{const m=bound(pk(sc(Q,c(k)),sc(pm(H,H),c("-.0225"))),a,b);if(!isgt(m,z))throw Error("clip polynomial "+a+" "+b+" "+num(m));return [k,a,b,num(m)]});
const hc=sq(c(".59953125")),B=c(".15"),L=c("2.875"),dl=sub(u,times(B,L)),C=c(".03477");
const Ko=cv(star(c(".55"),sq(add(star(c(".89"),sx(c(".159"))),c(".09")))),star(c(".9175"),c(".46")));
const oldMax=cv(star(sq(c(".14")),hc),pow(sub(u,star(c(".14"),L)),3));
const minBase=cv(star(C,c(".96"),pow(dl,3)),star(B,c(".64"),c(".70")));
const maxTail=star(Ko,cv(sub(L,two),L));
const small1=star(sub(c(".0381"),C),f(4,27),pow(c(".70"),4));
const small2=star(sub(c(".0352"),C),f(4,27),pow(c(".86"),4));
const M2=cv(star(sq(B),hc),star(dl,sq(c(".64"))));
const Ktail=cv(star(sq(B),hc,sq(L)),star(f(4),sq(dl),B));
const pay=add(c(".006"),star(c(".62"),add(c(".012"),C)));
const tests=[
 ["old .14 maximum",oldMax,C],
 ["small initial",small1,c(".00012")],
 ["small second",small2,c(".00012")],
 ["old small mu high s",M2,C],
 ["tail upper weight (low x alternative)",Ktail,c(".345")],
 ["threshold swap",maxTail,minBase],
 ["integrated common K coefficient",pay,c(".035")]
];
for(const [t,v,w] of tests)if(!isgt(w,v))throw Error(t+" "+num(v)+" "+num(w));
console.log(JSON.stringify({vals,tests:tests.map(([t,v,w])=>[t,num(v),num(w)])},null,2));
