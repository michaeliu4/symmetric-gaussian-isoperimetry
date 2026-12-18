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

function gt(a,b){if(q(a)[0]<=q(b)[1])throw Error("lower sign "+q(a)+" vs "+q(b))}
function lt(a,b){gt(b,a)}
const sin=(x,n)=>sum(list(n+1,i=>div(mul(i%2?-1:1,power(x,2*i+1)),Array.from({length:2*i+1},(_,j)=>BigInt(j+1)).reduce((a,b)=>a*b,1n))));
for(const [edge,j] of [[".24",".03558"],[".30",".09844"],[".35",".14704"],[".38",".17504"],[".40",".19333"],[".45",".23807"],[".50",".28186"],[".707",".46422"]])lt(power(sin(add(".635",j),4),3),edge);
gt(power(sin(".637",5),3),".2103");gt(power(sin("1.102",5),3),".71");lt(power(sin(".435",4),3),".075");
const T=".008",H=".01824",V=".01772",Q=".95962",m=".9792",z=".069",rho=".473",K="1.071";
const sqchi=div(add(div(mul(4,T),3),mul(".2",H)),"1.75"),zet=".9855",
 n=add(zet,mul(".2",sqrt(div(mul(sqchi,V),Q))));
lt(div(mul(".2",n),sub(mul(2,Q),sqrt(Q))),".2103");
lt(add(sqchi,sqr(div(n,sub(mul(2,sqrt(Q)),1)))),K);
lt(mul(".2",add(sqrt(mul(".62",T)),sqrt(mul(K,z)))),z);
const R=".075",mR=sub(m,R), Delta=".92", p=".2", op=".253";
const H0=".039";lt(add(H,div(mul(".04",plus(1,mul("1.174",T),V)),add(1,m))),H0);
lt(div(z,sqrt(".854")),R);lt(sub(sqrt(z),mul(".15",z)),op);lt(add(1,div(op,mul(".15",rho))),"4.57");
const bc=mul(".04",sqrt(div(mul(rho,"1.174"),".854")));
lt(bc,".03226");
const vT=mul(p,sqrt(V)),ns=div(mul(".04",plus(mul("2.611",T),mul(".627",H))),"1.75");
lt(sqrt(mul(ns,add(1,sqr(div(R,mR))))),".0273");
lt(times(div(sqrt(z),mR),add(1,div(".04",Delta)),mul(rho,p)),".0287");
lt(mul(div(sqrt(z),mR),bc),".00938");
lt(vT,".02663");
const hwidth=sub(div(1,5),div(1,sqrt(26)));
const gder=add(times(3,hwidth,add(1,times(".20",2,".62"))),mul(".0004",div(4,3)));
const db=add(times(3,hwidth,".20",".12"),times(".20",sqr(".024")));
lt(div(gder,mul(".006","1.75")),"1.89");lt(div(db,mul(".00012","1.75")),"1.89");
const jov=add(div(mul(".04",add(T,times(".20",sqr(".668"),H))),"1.75"),sqr(".002"));
const bw=pplus; // numeric verification only below
const base0=plus(div(5,3),neg(times(div(25,12),".01125")),times(sub("3.05",div(25,12)),".20",sqrt(mul(2,H))),times(8,".04",H0),mul(100,jov),times(22,".62",".04",T));
lt(base0,"1.720");
const u0=plus(".0273",".0287",".00938"),u1=div(add(mul(".0287","4.57"),".00938"),2),r0=add(".03226",mul(".02663",u0)),r1=add(div(".03226",2),mul(".02663",u1));
const E0=add(sqr(u0),sqr(div(r0,m))), E1=mul(2,add(mul(u0,u1),div(mul(r0,r1),sqr(m))));
lt(E0,".00549");lt(E1,".01055");
const Rc=add(22,mul("1.89","1.6")),bnd=plus(base0,times("1.89",div(8,3),".04",H0),mul(Rc,E0));
lt(bnd,"1.866");lt(mul(Rc,E1),".265");
gt(div(mul(rho,sqr(".96")),mul(".2401",sub(1,times(".9745",".04")))),"1.889");
console.log("B124 directed endpoint, spectral-concentration, reset, and slope signs all pass.");
