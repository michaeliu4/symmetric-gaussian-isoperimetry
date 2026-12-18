// Exact endpoint replay for G269 section 3.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d}const h=gcd(n,d);return[n/h,d/h]};
const Q=s=>{let [a,b=""]=String(s).split(".");return rat(BigInt(a+b),10n**BigInt(b.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>rat(a*c,b*d), inv=([a,b])=>rat(b,a), div=(a,b)=>mul(a,inv(b)), cmp=(a,b)=>sub(a,b)[0], sq=a=>mul(a,a);




const [p,U,g,w,s,h,sig,mu,r,A]=[".26824",".2714",".4882",".657",".43",".30",".588",".572",".4525",".3492"].map(Q);
const [one,two,four]=[1,2,4].map(Q), Y0=Q(".820");
const Cl=add(div(Q(".101"),two),div(mul(Q(".75"),sq(sub(one,r))),mu));
const Ce=div(mul(Q(".75"),sq(r)),mu);
const q=sub(sub(one,mul(sq(U),add(g,mul(two,h)))),mul(w,U));
const H0=mul(mul(mul(p,g),w),sq(add(one,div(h,Y0))));
const H1=neg(div(mul(mul(mul(mul(mul(two,p),g),w),h),add(one,div(h,Y0))),sq(Y0)));
const Qs=div(mul(U,sq(sub(w,mul(U,g)))),mul(mul(four,g),w));
for(const [ds,e0,e1,e2] of [[".220",".000998",".000700",".001179"],[".321",".012613",".002515",".015835"]]){
 const D=Q(ds),d=sub(D,Q(".220")),Y=add(Y0,mul(Q(".350"),d));
 const delta=div(mul(sq(U),sub(mul(mul(two,Y),add(one,s)),g)),sig);
 const psi=sub(mul(g,sq(add(one,s))),div(mul(sub(Y,g),sq(s)),D));
 const lambda=sub(Q(".297"),mul(Q(".115"),d));
 const Z=add(mul(mul(two,sq(U)),sub(Y,g)),div(mul(mul(mul(U,sq(U)),w),sq(add(Y,h))),mul(sig,g)));
 const H=sub(add(H0,mul(H1,sub(Y,Y0))),div(mul(Qs,sq(h)),D));
 const out=[sub(sub(q,Cl),lambda),sub(sub(sub(q,Z),Ce),mul(lambda,add(one,delta))),sub(add(H,mul(lambda,psi)),A)];
 if(out.some((x,i)=>cmp(x,[e0,e1,e2].map(Q)[i])<=0))throw new Error("margin");
 console.log({D:ds,margin:out.map(([n,d])=>Number(n)/Number(d))});
}
