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
const H=[0,-1,0,div(1,3)], DD=[0,1,"-.5",div(-1,3),".25"];
const A=".35",c=".765",txy=pp([1,A],H),U=pplus(DD,ps(txy,neg(c))).slice(1);
function choose(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z}
function bern(p,a,b,n=p.length-1){
 const d=sub(b,a), z=list(n+1,j=>mul(power(d,j),sum(p.map((y,k)=>k<j?q(0):times(q(choose(k,j)),power(a,k-j),y)))));
 return list(n+1,k=>sum(z.slice(0,k+1).map((y,j)=>mul(y,div(q(choose(k,j)),q(choose(n,j)))))));
}
function ap(M,j){return list(j,()=>0).concat(M)}
function gt(x,y){if(q(x)[0]<=q(y)[1])throw Error("lower not proved at "+fmt(x)+" > "+fmt(y))}
function lt(x,y){gt(y,x)}
function fmt(a){return q(a).map(v=>{const d=v<0n?-v:v;let x=d.toString().padStart(56,"0");return (v<0n?"-":"")+x.slice(0,-55)+"."+x.slice(-55,-39)}).join(" ~ ")}
for(const [a,b] of [["1.7","2.4"],["2.4","2.6"],["2.6","2.7"],["2.7","3"],["3","4"]]){const minc=bern(U,a,b).reduce((u,v)=>u[0]<v[0]?u:v);gt(minc,0);out.push("shifted exponent cubic "+a+" "+b+" minimum "+fmt(minc));}
const momentCache=new Map();
function moment(m,lambda,lo) {
 const key=m+":"+q(lambda)+":"+q(lo);if(momentCache.has(key))return momentCache.get(key);
 let a=div(lo,4), coeff=q(1), total=q(0), wd=power(a,m+1), a2=sqr(a), p=mul(-16,lambda);
 for(let i=0;i<90;i++){
  const d=m+2*i+1;total=add(total,mul(coeff,div(sub(1,wd),d)));
  coeff=mul(coeff,div(p,i+1));wd=mul(wd,a2);
 }
 const err=div(q(coeff),m+181)[1];
 const res=mul(power(4,m+1),[total[0]-err,total[1]+err]);momentCache.set(key,res);return res;
}
function integ(P,lambda=1,lo=0){return sum(P.map((c,m)=>mul(c,moment(m,lambda,lo))))}
const qp=div(times(A,sub(1,mul(c,A)),13),mul(12,add(1,A)));lt(qp,".206");
function expSmall(x){
 x=q(x);let k=q(1),sum=q(1);for(let i=1;i<=50;i++){k=mul(k,div(x,i));sum=add(sum,k)}
 return [sum[0]-1n,sum[1]+1n]; // |x|<=.3; Taylor remainder < 1e-55
}
gt(expSmall(div(mul(-2,A),3)),".791");
const tailx=sub(-16,neg(times(div(times(A,sub(1,mul(c,A))),add(1,A)),div(52,3))));
lt(tailx,"-12.70");
// e^-12.7 <= (e^-.254)^50 by interval power.
lt(div(times(64,power(expSmall("-.254"),50)),add(3,div(4,add(1,mul(A,4))))),".000043");
for(const [j,l,b,m,t0] of [[3,"1","1.958","-.488","1.25"],[2,".76","1.968","-.534","1.05"]]){
 const e=add(1,mul(A,t0)), fo=add(div(1,e),div(add(1,mul(A,l)),sqr(e))), fd=neg(add(div(A,sqr(e)),div(times(2,A,add(1,mul(A,l))),power(e,3))));
 lt(m,fd);lt(b,sub(fo,mul(fd,t0)));lt(b,2);
 const K0=ap(pp([b,m],[sqr(l),mul(-2,l),1]),j-1);
 const K=[0].concat(K0.map((x,i)=>div(x,i+1))); gt(sum(K.map((x,i)=>mul(x,power(4,i)))),0);
 const J=ap([neg(div(l,j)),div(1,j+1)],j), step=div(mul(l,j+1),j), JH=pp(J,H),JH2=pp(JH,H);
 const a0=integ(J), a1=sub(integ(JH),mul(".791",integ(K))), hp=integ(JH,1,step);
 const rem=sum([mul(div(5,24),integ(JH2,1,step)),mul(".25",integ(JH2,".897",step)),mul(div(1,24),integ(JH2,".794",step))]);
 const b1=ps(pp([1,1],[1,1]),add(a0,".000043")),b2=ap(ps(pp([1,1],[1,1]),a1),1);
 const b3=ap(ps(pp([1,neg(c)],[1,neg(c)]),rem),2),b4=ap(ps([1,1],neg(times(add(1,c),hp))),2);
 // For the positive rem choose the upper endpoint as a constant; for hp use lower.
 const P=pplus(pplus(b1,b2),pplus(b3,b4)); // interval polynomial arithmetic retains all cross-term errors
 for(const [u,v] of [["0",".175"],[".175",".35"]]){
 const M=bern(P,u,v).reduce((x,y)=>x[1]>y[1]?x:y);
 lt(M,0);out.push("j="+j+" a band "+u+"…"+v+": upper Bernstein coefficient "+fmt(M));
 }
 out.push("j="+j+" moments "+[a0,a1,hp,rem].map(fmt).join("; "));
}
for(const line of out)console.log(line);
const pi=[q("3.1415926535897932384626433832795028841971")[0],q("3.1415926535897932384626433832795028841972")[1]];
function f0(t){
 let x=div(t,2), w=x, term=q(1), u=q(0), XX=neg(sqr(x));
 for(let i=0;i<26;i++){u=add(u,div(mul(w,term),2*i+1));term=mul(term,div(XX,i+1))}
 const err=div(mul(term,w),53)[1];u=[u[0]-err,u[1]+err];
 return mul(expSmall(sqr(x)),sub(div(sqrt(pi),2),u));
}
const fc=f0(".35"),fh=f0("1.05"),g=div(sub(1,mul("1.05",fh)),2), hh=div(sub(fh,mul("1.05",g)),2),D=sub(sub(fc,fh),mul(".70",g));
const low=div(sub(mul(2,D),mul(".49",hh)),mul(".70",D));gt(low,".597");
console.log("F(.35) "+fmt(fc)+", F(1.05) "+fmt(fh)+", comparison omega "+fmt(low));