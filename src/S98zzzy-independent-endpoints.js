// Exact endpoint replay for S98zzzy section 2.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d}const h=gcd(n,d);return[n/h,d/h]};
const Q=s=>{let [a,b=""]=String(s).split(".");return rat(BigInt(a+b),10n**BigInt(b.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>rat(a*c,b*d), inv=([a,b])=>rat(b,a), div=(a,b)=>mul(a,inv(b)), cmp=(a,b)=>sub(a,b)[0], sq=a=>mul(a,a);
const p=Q(".262"), b=Q(".2591"), c=Q(".745"), eta=Q(".948"), one=Q(1), zero=Q(0), two=Q(2), g3=Q(3), D=Q(35), t=Q(".604");
for(const [ks,js,gs,Ys,yls,yus,a0s,a1s,a2s] of [
 [".230",".306",".490",".74",".70937627",".70937628",".01821",".01010",".00254"],
 [".222",".300",".491",".71",".70701998",".70701999",".01689",".00900",".00165"]
]){
const [K,j,g,Y,yl,yu,a0,a1,a2]=[ks,js,gs,Ys,yls,yus,a0s,a1s,a2s].map(Q);
const implied=y=>sub(mul(sq(b),add(mul(D,sq(y)),y)),add(one,K));
if(cmp(implied(yl),zero)>=0||cmp(implied(yu),zero)<=0)throw new Error("endpoint y bracket");
const q=mul(sub(one,mul(sq(p),g)),sub(one,mul(p,c))), h=mul(mul(b,c),g);
const den=sub(mul(q,eta),mul(mul(mul(g3,h),sq(p)),sq(div(Y,g))));
if(cmp(den,zero)<=0)throw new Error("nonpositive denominator");
const e=div(t,sub(inv(Q(".857")),j));
const u=l=>div(mul(mul(g3,sq(p)),sub(add(t,mul(sub(j,q),l)),mul(h,sub(one,mul(sq(p),l))))),den);
const f=l=>sub(sub(div(g,yu),mul(sq(p),l)),u(l));
const H=l=>mul(sub(sub(inv(yl),sq(b)),mul(mul(D,sq(b)),g)),add(add(sub(add(t,mul(j,l)),g),mul(mul(g,sq(p)),l)),mul(sub(mul(two,yu),g),u(l))));
if([zero,e].some(l=>cmp(u(l),zero)<0||cmp(f(l),zero)<=0||cmp(H(l),zero)<0))throw new Error("sign precondition");
const actual=[
 sub(mul(K,sq(f(zero))),H(zero)),
 sub(mul(K,mul(f(zero),f(e))),div(add(H(zero),H(e)),two)),
 sub(mul(K,sq(f(e))),H(e))
];
if(actual.some((x,i)=>cmp(x,[a0,a1,a2][i])<=0))throw new Error("advertised bound fails");
if(ks===".222"&&cmp(sub(Q(".2495"),mul(b,yu)),mul(Q(".298"),K))<=0)throw new Error("final price");
console.log({K:ks,controls:actual.map(([n,d])=>Number(n)/Number(d))});
}
