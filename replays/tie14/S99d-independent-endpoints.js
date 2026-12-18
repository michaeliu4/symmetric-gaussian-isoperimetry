// Exact endpoint replay for S99d section 2.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const rat=(n,d=1n)=>{if(d<0n){n=-n;d=-d}const h=gcd(n,d);return[n/h,d/h]};
const Q=s=>{let [a,b=""]=String(s).split(".");return rat(BigInt(a+b),10n**BigInt(b.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d), neg=([a,b])=>[-a,b], sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>rat(a*c,b*d), inv=([a,b])=>rat(b,a), div=(a,b)=>mul(a,inv(b)), cmp=(a,b)=>sub(a,b)[0], sq=a=>mul(a,a);

const p=Q(".2714"), b=Q(".26824"), one=Q(1), zero=Q(0), two=Q(2);
for(const row of [
 ["33",".190",".560",".191",".500",".760","1.10",".489",".950",".69294493",".69294494",".01053",".01381",".01803"],
 ["27",".240",".548",".193",".588",".840",".99",".488",".940",".78061998",".78062000",".00060",".00385",".00796"],
 ["27",".205",".548",".193",".588",".782",".66",".491",".950",".76926724",".76926725",".00020",".00153",".00354"]
]){
 const [D,K,t0,j,sigma,Y,c,g,eta,yl,yu,a0,a1,a2]=row.map(Q),m=add(one,inv(sigma));
 const implied=y=>sub(mul(sq(b),add(mul(D,sq(y)),y)),add(one,K));
 if(cmp(implied(yl),zero)>=0||cmp(implied(yu),zero)<=0)throw new Error("endpoint y bracket");
 const q=mul(sub(one,mul(sq(p),g)),sub(one,mul(p,c))), h=mul(mul(b,c),g);
 const den=sub(mul(q,eta),mul(mul(mul(m,h),sq(p)),sq(div(Y,g))));
 if(cmp(den,Q(".565"))<=0)throw new Error("denominator");
 const e=div(t0,sub(inv(Q(".93")),j));
 const u=l=>div(mul(mul(m,sq(p)),sub(add(t0,mul(sub(j,q),l)),mul(h,sub(one,mul(sq(p),l))))),den);
 const f=l=>sub(sub(div(g,yu),mul(sq(p),l)),u(l));
 const H=l=>mul(sub(sub(inv(yl),sq(b)),mul(mul(D,sq(b)),g)),add(add(sub(add(t0,mul(j,l)),g),mul(mul(g,sq(p)),l)),mul(sub(mul(two,yu),g),u(l))));
 if([zero,e].some(l=>cmp(u(l),zero)<0||cmp(f(l),zero)<=0||cmp(H(l),zero)<0||cmp(add(mul(sq(p),l),u(l)),Q(".163"))>=0))throw new Error("sign precondition");
 const actual=[
  sub(mul(K,sq(f(zero))),H(zero)),
  sub(mul(K,mul(f(zero),f(e))),div(add(H(zero),H(e)),two)),
  sub(mul(K,sq(f(e))),H(e))
 ];
 if(actual.some((x,i)=>cmp(x,[a0,a1,a2][i])<=0))throw new Error("advertised bound fails");
 if(row[1]===".190"&&cmp(mul(b,yu),Q(".186"))>=0)throw new Error("first a bound");
 if(row[1]===".240"&&cmp(mul(b,yu),Q(".2095"))>=0)throw new Error("second a bound");
 if(row[1]===".205"&&cmp(mul(b,yu),Q(".2064"))>=0)throw new Error("third a bound");
 console.log({d:row[0],K:row[1],controls:actual.map(([n,d])=>Number(n)/Number(d))});
}

