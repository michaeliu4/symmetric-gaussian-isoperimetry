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

function eq(A,x){return sum(A.map((y,i)=>mul(y,power(x,i))))}
for(const [B,delta,ds,slope]of [[0,".4722",".0656",".741"],[".74",".4738",".067",0]])for(const u of [".485","2.44"]){
 const u2=sqr(u),u3=mul(u2,u),a=sub(add(mul(sub(1,B),u),mul(".48756",B)),add(delta,mul(slope,sub(u,".485"))));
 const T=".38";const N=ps([div(add("2.374",mul(".20","1.174")),"1.75"),div(mul(".20","1.106"),"1.75"),div("-2.374","1.75")],T);
 const V=ps([".587","1.106",".521"],T),p=mul(".04",add(1,mul(".0292",B))),dd=ps(V,"-.301");dd[0]=add(dd[0],1);
 const bound=sub(mul(a,1),mul(p,add(mul("1.23",u2),mul(".253",u3))));
 const poly=pplus(ps(dd,add(a,mul(ds,T))),ps(pplus(pplus(N,ps(V,mul("-.301",u2))),[add(mul("1.23",u2),mul(".253",u3))]),neg(p)));
 const valA=poly[0],valB=sum(poly);
 let mi=min([q(valA)[0],q(valB)[0]]);
 if(q(poly[2])[0]>0n){const v=div(neg(poly[1]),mul(2,poly[2]));if(v[0]>0n&&v[1]<S)mi=q(eq(poly,v))[0];}
 if(bound[0]<=0n||mi<=0n)throw Error("no sign");
 let fmt=x=>{let b=x.toString().padStart(56,"0");return b.slice(0,-55)+"."+b.slice(-55,-43)};
 console.log([B,u,fmt(bound[0]),fmt(mi)].join(" "));
}