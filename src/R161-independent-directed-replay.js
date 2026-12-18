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

function ch(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
const P=(t)=>new Map([["0,0",q(t)]]);
const Y=new Map([["1,0",q(1)]]), B=new Map([["0,1",q(1)]]);
const un=a=>a instanceof Map?a:P(a);
function s(...ps){const p=new Map;for(const v of ps)for(const [k,o] of un(v))p.set(k,add(p.get(k)??0,o));return p}
function m(...ps){let a=P(1);for(const z of ps){const p=new Map;for(const [k,u]of a)for(const [l,v] of un(z)){
  const [i,j]=k.split(",").map(Number),[h,f]=l.split(",").map(Number),code=(i+h)+","+(j+f);
  p.set(code,add(p.get(code)??0,mul(u,v)));
 }a=p;}return a}
const n=a=>m(-1,a), d=(a,b)=>s(a,n(b)), sq=a=>m(a,a);
function check(p,ya,yb,ba,bb,dy,db,lower,name){
 const ys=sub(yb,ya),bs=sub(bb,ba),co=new Map;
 for(const [k,u] of p){const [i,j]=k.split(",").map(Number); for(let r=0;r<=i;r++)for(let s=0;s<=j;s++){
  const key=r+","+s;co.set(key,add(co.get(key)??0,times(u,ch(i,r),ch(j,s),power(ya,i-r),power(ba,j-s),power(ys,r),power(bs,s))));
 }}
 const min=list(dy+1,i=>list(db+1,j=>sum([...co].map(([k,v])=>{
   const [r,s]=k.split(",").map(Number);if(r>i||s>j)return q(0);
   return times(v,div(ch(i,r),ch(dy,r)),div(ch(j,s),ch(db,s)));
 })))).flat().reduce((u,v)=>v[0]<u[0]?v:u);
 if(min[0]<=q(lower)[1])throw Error("Failed "+name);
 const z=min[0].toString().padStart(56,"0");console.log(name+": "+z.slice(0,-55)+"."+z.slice(-55,-43));
}
const g=".484", w=d("1.328",m("1.08",Y)),gI=div(1,g),Yg=m(Y,gI),BY=m(B,Y),b2=sq(B), AB=m(b2,Y), C1=sq(s(1,m(g,B)));
const e=m(s(gI,B),sq(d(1,w))), E=m(s(1,BY),d(Yg,1),sq(w)), D=s(1,m(2,w,d(Yg,1)),m(sq(w),d(1,m(s(2,BY),Yg))));
const J=s(m(C1,D),m(e,d(Y,g),s(2,m(B,s(g,Y)))));
check(J,".665",1,".15",".20",4,3,"1.0014","J");
check(d(C1,m("1.219",b2,J)),".665",1,".15",".20",4,5,"1.052","strict slope");
for(const [X,coeff]of [[".36","2.78"],[".33","2.35"]])for(const o of [".657",".76"])for(const up of [false,true]){
 const L=up?m("2.284",d(1,Y)):P(0),io=div(1,o);
 const p=d(m(C1,s(X,AB,n(m(E,d(1,AB))),n(m(e,s(1,m(B,io)),d(1,Y))),n(m(d(m(D,b2),m(B,e,io)),L)))),m(J,b2,s(m("1.219",s(X,AB,n(m(b2,L)))),m(coeff,L))));
 for(const [a,b]of [[".665",".772"],[".772",1]])check(p,a,b,".15",".20",5,7,X===".36"?".02025":".000615",X+" "+o+" "+up+" "+a);
}