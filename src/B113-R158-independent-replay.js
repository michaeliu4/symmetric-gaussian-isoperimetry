// B113: independent directed endpoint checks for R158.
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

const b=c(".12"),a=c(".078"),n0=c("2.60"),n1=c("3.70"),g=c(".495"),f0=c(".132"),S=c("1.021");
const pi=c("3.14159265358"),o=[];
function lt(a,b,k){if(!isgt(b,a))throw Error(k+" "+num(a)+" "+num(b));o.push([k,num(a),num(b)]);}
const aa0=star(c(".75"),a),t3=c("3.323");
const v0=sub(star(c("1.33"),b),cv(star(a,t3),star(f(3),add(u,cv(star(aa0,f(6)),t3)))));
const FL=cv(exneg(v0,11),star(f(6),sq(add(u,star(aa0,c("1.33"))))));
const AL=cv(star(f(15,144),sl(pi),exneg(star(c("1.806"),b),11)),pow(add(u,star(c(".75"),c("1.806"),b)),4));
const z0=cv(star(two,b),sl(pi));
const BL=cv(star(f(1,8),sl(pi),exneg(z0,11)),add(u,z0));
lt(f0,FL,"F lower");lt(c(".081"),AL,"positive derivative part");lt(c(".170"),BL,"radial derivative term");
const up=star(f(1,2),add(f0,star(b,add(star(c(".222"),c("1.072")),star(c(".35"),c("2.23")),cv(c(".649"),f(8))))));
const dn=star(c(".9429"),add(star(c(".985"),f0),star(c(".10"),sub(c(".170"),c(".063")))));
lt(up,dn,"reverse exterior");
const nt=add(star(c(".083"),c("2.23")),cv(sq(add(c(".5"),star(b,sx(star(c("1.89"),c("2.23"),f(1,2)))))),c(".982")));
lt(nt,c(".649"),"norm spread");
const wt=cv(add(c("3.574"),star(c(".4665"),c("1.17")),cv(sq(star(c(".4665"),c("1.048"))),star(f(4),c("3.574")))),c("1.8125"));
const jt=add(c("1.202"),star(c(".137"),c("1.17")),cv(c(".039"),c(".114")),cv(sq(star(c(".137"),c("1.048"))),star(f(4),c("1.202"))));
lt(wt,c("2.30"),"completed variance");lt(jt,c("1.78"),"Jacobi j");
function hinv(w){
 const den=sq(star(w,g)),m0=add(star(two,w),star(f(3),g)),m1=add(u,cv(star(two,g),w));
 return [add(cv(u,sq(g)),cv(star(m0,g),den)),cv(add(m0,star(m1,g)),den),cv(m1,den)];
}
for(const [w,caps] of [[c("1.7"),["7.496","8.004","2.235"]],[c("1.5"),["8.109","9.625","3.012"]]]){
 const h=hinv(w),cc=caps.map(c);lt(h[0],cc[0],"inverse cap a");lt(cc[1],h[1],"inverse cap b");lt(h[2],cc[2],"inverse cap c");
}
const rt0=c("2.85045");
lt(pow(rt0,3),sq(cv(c("9.625"),two)),"AMGM cube");
lt(add(star(sub(c("8.109"),star(f(3),rt0)),n0),star(c("3.012"),S)),c("1.94"),"H1 cap");
const Nu=c(".772");
const zz=cv(star(two,sq(b),Nu,c("1.072")),sub(u,star(Nu,sq(b))));
lt(zz,c(".025"),"cubic deficit");
const gg=rt(star(c("1.072"),c("1.78"))),b0=rt(cv(n0,f(260))),b1=sx(cv(n1,f(260)));
const rr=star(Nu,c("1.072"));
const Tlo=sub(u,add(star(gg[1],b0[1]),star(rr,sq(b0[1]))));
const Thi=sub(u,add(star(gg[0],b0[0]),star(rr,sq(b0[0]))));
lt(c("1.175"),cv(sq(Tlo),c(".62")),"rank trace endpoint");
const dT=star(cv(two,c(".62")),Thi,add(cv(gg[1],star(two,sl(star(f(260),n0)))),cv(rr,f(260))));
lt(dT,c(".09"),"rank trace derivative");
const v1=star(c("1.78"),sq(c("1.012")),c("1.072"));
const v2=cv(star(c("1.78"),c("2.30"),c("1.94")),star(two,sub(u,sq(c(".52")))));
const v3=star(c(".17"),sx(star(c("2.30"),c("1.94"),c("1.072"),f(1,2))));
function Phi(N){return add(sx(add(star(v1,sq(N)),v2)),v3);}
lt(Phi(n1),f(6),"covariance cap");lt(sx(v1),c("1.40"),"covariance slope");
lt(c(".288"),sub(sub(star(c(".95"),n0),c("1.723")),star(b0[1],Phi(n0))),"coefficient endpoint");
lt(c(".65"),sub(c(".95"),add(cv(f(6),star(two,sl(star(f(260),n0)))),star(b1,c("1.40")))),"coefficient derivative");
lt(star(c(".0144"),c("1.10")),c(".11892"),"first polynomial tail");
lt(add(star(c(".027364"),c("1.10")),star(c(".00084"),sq(c("1.10")))),c(".1286035"),"last polynomial tail");
console.log(JSON.stringify(o,null,2));
