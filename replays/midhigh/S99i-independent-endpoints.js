// Exact endpoint replay for S99i section 2.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d}const h=gcd(n,d);return[n/h,d/h]};
const Q=s=>{let [a,b=""]=String(s).split(".");return rat(BigInt(a+b),10n**BigInt(b.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>rat(a*c,b*d), inv=([a,b])=>rat(b,a), div=(a,b)=>mul(a,inv(b)), cmp=(a,b)=>sub(a,b)[0], sq=a=>mul(a,a);



const one=Q(1),zero=Q(0),two=Q(2),t0=Q(".565");
for(const row of [
 ["36",".140",".2898",".3074",".258",".500",".694","1.14",".486",".948",".656",".60031683",".60031684",".01924",".01879",".01899"],
 ["25",".300",".2898",".2939",".230",".565",".817","1.10",".486",".934",".585",".76712467",".76712469",".000807",".00500",".01037"],
 ["25",".245",".2898",".2939",".230",".565",".768",".79",".490",".944",".520",".75030500",".75030501",".00174",".00335",".00564"],
 ["25",".230",".2898",".2939",".230",".565",".751",".68",".4915",".946",".441",".74565370",".74565371",".00156",".00247",".00384"],
 ["25",".290",".3028",".3074",".258",".565",".796","1.18",".4835",".930",".685",".73045259",".73045260",".00159",".00395",".00774"],
 ["25",".216",".3028",".3074",".258",".565",".731",".83",".4895",".944",".585",".70862586",".70862587",".00317",".00210",".00173"]
]){
 const [D,K,b,p,j,sigma,Y,c,g,eta,e,yl,yu,a0,a1,a2]=row.map(Q),m=add(one,inv(sigma));
 const implied=y=>sub(mul(sq(b),add(mul(D,sq(y)),y)),add(one,K));
 if(cmp(implied(yl),zero)>=0||cmp(implied(yu),zero)<=0)throw new Error("endpoint y bracket");
 const q=mul(sub(one,mul(sq(p),g)),sub(one,mul(p,c))),h=mul(mul(b,c),g);
 const den=sub(mul(q,eta),mul(mul(mul(m,h),sq(p)),sq(div(Y,g))));
 if(cmp(den,Q(".443"))<=0)throw new Error("denominator");
 const u=l=>div(mul(mul(m,sq(p)),sub(add(t0,mul(sub(j,q),l)),mul(h,sub(one,mul(sq(p),l))))),den);
 const f=l=>sub(sub(div(g,yu),mul(sq(p),l)),u(l));
 const H=l=>mul(sub(sub(inv(yl),sq(b)),mul(mul(D,sq(b)),g)),add(add(sub(add(t0,mul(j,l)),g),mul(mul(g,sq(p)),l)),mul(sub(mul(two,yu),g),u(l))));
 if([zero,e].some(l=>cmp(u(l),Q(".074"))<=0||cmp(f(l),zero)<=0||cmp(H(l),zero)<0||cmp(add(mul(sq(p),l),u(l)),Q(".232"))>=0))throw new Error("sign precondition");
 const out=[
  sub(mul(K,sq(f(zero))),H(zero)),
  sub(mul(K,mul(f(zero),f(e))),div(add(H(zero),H(e)),two)),
  sub(mul(K,sq(f(e))),H(e))
 ];
 if(out.some((x,i)=>cmp(x,[a0,a1,a2][i])<=0))throw new Error("advertised bound fails");
 console.log({d:row[0],K:row[1],controls:out.map(([n,d])=>Number(n)/Number(d))});
}

