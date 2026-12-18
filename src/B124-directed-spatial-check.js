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

const pl=pp(pp(pplus(Q,[1]),pplus(Q,[1])),pplus(Q,[3]));const ph=list(10,i=>i===9?1:0),sp=[1,1];
const T0=[0], T1=[".02","-.08",".12","-.08",".02"],T2=[0,".11"],VV=22;
const w=[[".075",".24",".60",".65",".135","0"],[".24",".30",".50",".65",".135",".03558"],[".30",".35",".40",".65",".135",".09844"],[".35",".38",".30",".70",".135",".14704"],[".38",".40",".36",".70",".135",".17504"],[".40",".45",".33",".70",".135",".19333"],[".45",".50",".31",".65",".135",".23807"],[".50",".708",".100",".30",".19",".28186"],[".707","1","0","0",".19",".46422"]];
function signs(lo,hi,ww,th,c,j,left,T,high){
 const h=sub(lo,".205"),dd=high?sqr(sub(hi,".075")):h[0]>0n?sqr(h):q(0);
 const base=left?pplus(ps(pl,div(5,48)),ps(hm,".20")):pplus(pplus([sub(div(5,3),"3.05")],ps(Q,"3.05")),ps(hm,8));
 const DL=pplus(base,ps(Q,mul(100,sqr(j)))),Dc=d(pp(sp,pplus(DL,ps(Q,VV))),ps(Q,div(sqr(".205"),".00288")));
 const B=ps(d(pp(pplus([mul(c,dd)],T),Dc),ps(pp(pp(Q,Q),sp),dd)),22);
 const A=pplus(pp(DL,left?[mul(16,ww)]:ps(pplus(pp(Q,Q),pplus(ps(pp(Q,d(Q,[1])),th),ps(pp(d(Q,[1]),d(Q,[1])),div(sqr(th),2)))),ww)),ps(pp(DL,left?pl:ph),".012"));
 const ax=pp(A,Dc),bx=pp(B,left?pl:ph),SD=pp(left?pl:ph,Dc),rr=d(pplus(ax,bx),SD);
 return [dd[1]===0n?[1]:B,rr,d(ps(pp(ax,bx),4),pp(rr,rr))];
}
function rec(B,A,C,a,b,deep=0){if(nz(bern(B,a,b))&&(nz(bern(A,a,b))||nz(bern(C,a,b))))return deep;if(deep>=15)throw Error("failed "+a+":"+b);const m=div(add(a,b),2);return Math.max(rec(B,A,C,a,m,deep+1),rec(B,A,C,m,b,deep+1));}
for(const [lo,hi,ww,th,c,j] of w){let depth=0;for(const high of [false,true]){
 let ss=signs(lo,hi,ww,th,c,j,true,T0,high);depth=Math.max(depth,rec(...ss,0,1));for(const T of [T1,T2]){
 ss=signs(lo,hi,ww,th,c,j,false,T,high);
 for(const [a,b]of [[1,2],[2,4],[4,6]])depth=Math.max(depth,rec(...ss,a,b));
 if(!nz(shifted(ss[0],6))||!ss.slice(1).some(P=>nz(shifted(P,6))))throw Error("tail failed "+lo);
 }}console.log(lo+" depth "+depth);
}
