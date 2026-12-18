// S98zl. Directed rational endpoint checks.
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

const specs=[
 [".12","1.014",["3.3",".87",".59",".57"],".29","2","4.96",".392",".23","10",[".25"],[".419"]],
 [".15","1.022",["3.3","1.11",".69",".63",".62"],".24","1.8","4.69",".457",".17","8",[".19",".23"],[".522",".507"]],
 [".17","1.03",["3.3","1.33",".80",".69",".67"],".19","1.7","4.44",".506",".10","6",[".118",".15",".18"],[".691",".636",".606"]]
];
function lt(a,b,msg){if(!isgt(b,a))throw Error(msg+" "+num(a)+" "+num(b));}
let output=[];
for(const [A,BB,TT,SS,H,MM,DD,MU,KK,E,limits] of specs) {
 const a=c(A),B=c(BB),S=c(".62"),sig=c(SS),h=c(H),M=c(MM),D=c(DD),mu=c(MU),K=c(KK),a2=sq(a);
 const m=sub(c(".497"),times(c("3.24"),a2));
 const kap=add(c("1.79"),cv(star(c(".79"),c("3.24"),a2),m));
 const d1=sub(u,star(B,kap,a2)),d2=sub(u,star(sq(B),sq(a2)));
 lt(z,d1,"weighted floor");lt(z,d2,"Schur floor");
 lt(star(add(u,star(c(".413"),a2)),sx(add(u,star(c("1.03"),a2)))),B,"upper pressure");
 let lBounds=[];
 for(let i=0;i+1<TT.length;i++){
  const l=c(TT[i]),v=times(f(1,2),l);
  const rho=add(u,cv(times(a2,add(star(sx(times(v,S)),add(sx(S),times(c("1.8"),a))),times(v,S))),m));
  const cubic=star(pow(c("2.125"),3),sx(S),pow(add(sx(add(v,c(".02"))),c(".077")),3));
  const zu=add(times(f(1,2),B),times(a2,sub(cubic,times(c(".285"),l))));
  const nxt=cv(star(B,rho,zu),times(d1,d2));lt(nxt,c(TT[i+1]),"bootstrap");lBounds.push(num(nxt));
 }
 const l=c(TT.at(-1)),s=sx(star(S,l,f(1,2)));
 const dR1=times(f(1,4),add(u,cv(star(s,a,M),h)));
 const dR2=star(cv(a,h),add(star(add(u,star(c("1.03"),a2)),plus(u,sig)),star(a2,M,add(c("2.896"),star(c("1.03"),s,a2)))));
 const dR3=add(star(c(".515"),a2),star(c(".266"),sq(a2),add(u,star(s,a2,M))));
 const DR=cv(add(dR1,dR2,dR3),sub(u,times(c("2.03"),a2)));
 lt(DR,D,"Steklov bound");
 let odd=[];
 for(let i=0;i<E.length;i++){
  const jj=add(times(c("1.03"),D),cv(star(c("2.26"),S,sq(c("1.03")),pow(a,3),D),sq(add(c(E[i]),star(c("1.03"),a2)))));
  lt(jj,c(limits[i]),"odd drift");odd.push(num(jj));
 }
 if(A===".17"){
  const bb=times(c("1.03"),a2);
  const mm=sub(sub(u,times(c("3.24"),a2)),star(S,sq(cv(bb,add(c(".075"),bb)))));
  const j0=add(times(c("1.03"),D),times(c("2.06"),sx(cv(star(add(u,star(f(4),a2)),a,S,D),star(f(3),h,mm)))));
  lt(j0,c(".762"),"drift start");odd.unshift(num(j0));
 }
 const mass=cv(f(3),sub(u,times(two,mu)));
 const Dp2=star(sq(a2),S,add(l,star(two,a2,add(c(".664"),times(c("3.10"),l)))));
 const left=star(sig,sub(u,cv(mass,star(f(4),sq(K)))));
 const r1=cv(star(add(sig,c(".203")),mass),star(f(16),sq(K)));
 const r2=cv(star(f(27),mass),star(f(256),sq(K)));
 const r3=times(two,sx(star(Dp2,add(u,mu),mass,f(1,3))));
 const right=add(r1,r2,mu,r3,star(sq(K),Dp2));
 lt(right,left,"odd Jacobi");
 output.push({alpha:A,lBounds,steklov:num(DR),odd,jacobi:[num(left),num(right)]});
}
console.log(JSON.stringify(output,null,2));
