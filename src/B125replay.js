// Directed fixed-point intervals. No floating-point arithmetic in a proof check.
const S = 10n**55n;
function F(a,b){if(b<0n){a=-a;b=-b}return a>=0n?a/b:-((-a+b-1n)/b)}
const C=(a,b)=>-F(-a,b);
function q(v){if(Array.isArray(v))return v;let a=String(v),sg=1n;if(a[0]==="-"){sg=-1n;a=a.slice(1)}let [i,j=""]=a.split(".");let n=sg*BigInt((i||"0")+j),d=10n**BigInt(j.length);return [F(n*S,d),C(n*S,d)]}
function add(u,v){u=q(u);v=q(v);return[u[0]+v[0],u[1]+v[1]]}
function neg(a){a=q(a);return[-a[1],-a[0]]}
function sub(a,b){return add(a,neg(b))}
const min=(a)=>a.reduce((x,y)=>x<y?x:y), max=a=>a.reduce((x,y)=>x>y?x:y);
function mul(u,v){u=q(u);v=q(v);const w=u.flatMap(x=>v.map(y=>x*y));return[F(min(w),S),C(max(w),S)]}
function div(u,v){u=q(u);v=q(v);if(v[0]<=0n&&v[1]>=0n)throw Error("zero denominator");const x=u.flatMap(a=>v.map(b=>[F(a*S,b),C(a*S,b)]));return[min(x.map(e=>e[0])),max(x.map(e=>e[1]))]}
function isq(n){if(n===0n)return 0n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const s=(r+n/r)/2n;if(s>=r)return r;r=s}}
function sqr(a){a=q(a);if(a[0]>=0n)return[F(a[0]**2n,S),C(a[1]**2n,S)];if(a[1]<=0n)return sqr(neg(a));return[0n,C(max(a.map(x=>x*x)),S)]}
function sqrt(a){a=q(a);if(a[0]<0n)throw Error("negative radicand");const x=isq(a[0]*S),y=isq(a[1]*S);return[x,y+(y*y<a[1]*S?1n:0n)]}
const fun=(vs,f)=>vs.reduce(f), plus=(...vs)=>fun(vs,add), times=(...vs)=>fun(vs,mul), power=(a,n)=>n===0?q(1):times(...Array(n).fill(a));

const out=[];
const list=(m,f)=>Array.from({length:m},(_,i)=>f(i));
const sum=xs=>xs.reduce(add,q(0));
const pplus=(A,B)=>list(Math.max(A.length,B.length),i=>add(A[i]??0,B[i]??0));
const ps=(A,x)=>A.map(a=>mul(a,x));
const pp=(A,B)=>list(A.length+B.length-1,j=>sum(A.map((a,i)=>mul(a,B[j-i]??0))));

function ch(n,k){if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v}
function bern(A,a,b){const k=A.length-1;const d=sub(b,a), p=list(k+1,i=>mul(power(d,i),sum(A.slice(i).map((y,j)=>times(y,q(ch(i+j,i)),power(a,j))))));return list(k+1,j=>sum(p.slice(0,j+1).map((x,i)=>mul(x,div(q(ch(j,i)),q(ch(k,i)))))));}
function shifted(A,a){return list(A.length,i=>sum(A.slice(i).map((y,j)=>times(y,q(ch(i+j,i)),power(a,j)))))}
function nz(A){return A.every(x=>q(x)[0]>=0n)}
const n=A=>ps(A,-1), d=(A,B)=>pplus(A,n(B)),s=[0,1],Q=pp(s,s),hm=[1,-1,-1,1],D=pplus(ps(Q,2),ps(hm,7));

const pp2=pp,s0=[0,1],q2=pp(s0,s0),s3=pp(s0,q2);
const n2=P=>ps(P,-1),d2=(P,Q)=>pplus(P,n2(Q)), add2=(...ps)=>ps.reduce(pplus,[0]);
const m2=(...ps)=>ps.reduce(pp2,[1]); const c=(v)=>[v];
const hDen=[".30",".70"],u2=pp(hDen,hDen),pressure=["1","-.044"],den=m2(s0,u2,pressure);
const HH=["1.28","-.32",".032"],HHnum=d2(pp(hDen,HH),[".89"]);
const pH=["0",".192",sqr(".735")], p0=[sub(mul(".209",sub("1.04",mul(".11","1.25"))),".056"),mul(".209",".11"),div(add(sqr(".65"),".0065"),"1.82")];
const d0e=add2(ps(m2(s0,HHnum),"1.78"),m2(den,d2(d2(pH,p0),ps(s0,".12"))),
 ps(m2(u2,pressure),mul(".261",".915")));
const d1e=add2(m2(s0,pp(HHnum,HHnum)), ps(m2(den,s0),".12"));
const delta=["-1",".044","1"];
const FP=["-.17965",".65"],N=[".52465",".085"];
const UB=d2(FP,ps([".04",".93"],".5137")),VB=add2(N,ps(s0,mul(".5137",".506")));
const A1=d2(m2(den,add2(ps(m2(d2(q2,[1]),FP,N),2),ps(N,times(2,".01125",".4855")),ps(s3,neg(mul("1.752",".02092"))))),pp(delta,d0e));
const A2=d2(m2(den,d2(q2,[1]),pp(N,N)),pp(delta,d1e));
const AA=add2(A2,ps(m2(den,pp(VB,VB)),2)),BB=add2(A1,ps(m2(den,UB,VB),4)),CC=ps(m2(den,UB,UB),2);
const Dis=d2(ps(pp(AA,CC),4),pp(BB,BB));
function rec(A,B,C,l,r,depth=0) {
 if(nz(bern(A,l,r))&&(nz(bern(B,l,r))||nz(bern(C,l,r))))return depth;
 if(depth>=16)throw Error("failed "+l+" to "+r);
 const m=div(add(l,r),2);
 return Math.max(rec(A,B,C,l,m,depth+1),rec(A,B,C,m,r,depth+1));
}
function ch2(n,k){if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v}
const lhs=[".224","-.506",".09108",".2024","0","0",".1518"];
for(const [a,b]of Array.from({length:16},(_,i)=>[div(i,16),div(i+1,16)]))if(!nz(bern(lhs,a,b)))throw Error("blend slope failed");

function gtn(a,b){if(q(a)[0]<=q(b)[1])throw Error("endpoint preflight failed")}
gtn(power("1.027468",50),power("1.015",91));gtn(power("1.351529",50),power("1.18",91));
const I=div(mul("1.06",sqr(".623")),"1.58"),J=div(add(sqr(".65"),".0065"),"1.82");
const delay0=div(mul(sub(sqr(".57"),sqr(".22")),".027468"),"1.82"),delay1=div(mul(sub(sqr(".65"),sqr(".57")),".351529"),"1.82");
gtn(sub(add(".2079",I),plus(J,delay0,delay1)),".209");gtn(".261",I);
gtn(power("1.25",9),power("1.04",50));gtn(power("2.5",9),power("1.1775",50));gtn(power(".915",5),sqr(".8"));
gtn(add(".49",mul(".22",sub(sqrt(".96"),1))),".4855");

for(const [l,r]of [["1.29","1.4"],["1.4","1.75"],["1.75","2.1"],["2.1","2.5"]]){
 if(!nz(bern(UB,l,r))||!nz(bern(d0e,l,r)))throw Error("positive precondition");
 console.log(l+" to "+r+" at depth "+rec(AA,BB,Dis,l,r));
}