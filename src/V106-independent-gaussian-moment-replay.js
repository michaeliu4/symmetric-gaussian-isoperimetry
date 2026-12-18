// Independent exact-rational replay of V106 Gaussian moment table.
// Run with Node.js; no dependencies. e^{-u}'s 90-term Taylor remainder
// is bounded by u^90/90! for every u>=0. Use absolute polynomial mass.
const abs = x => x < 0n ? -x : x;
function gcd(x,y){x=abs(x);y=abs(y);while(y){[x,y]=[y,x%y]}return x}
function f(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);if(b<0n)d=-d;return [a/d,b/d]}
const zero=f(0),one=f(1);
const add=([a,b],[c,d])=>f(a*d+b*c,b*d), neg=([a,b])=>[-a,b];
const sub=(a,b)=>add(a,neg(b)), mul=([a,b],[c,d])=>f(a*c,b*d);
const dv=([a,b],[c,d])=>f(a*d,b*c), pow=([a,b],k)=>f(a**BigInt(k),b**BigInt(k));
const gt=(a,b)=>sub(a,b)[0]>0n, ab=([a,b])=>[abs(a),b];
const poly=(...e)=>Object.fromEntries(e);
function pmul(a,b){const ans={};for(const [i,c] of Object.entries(a))for(const[j,d]of Object.entries(b)){const s=+i+ +j;ans[s]=add(ans[s]??zero,mul(c,d))}return ans}
function integral(p,lambda,a,b){let base=zero,err=zero;for(const [k,c] of Object.entries(p)){const h=+k;let s=zero,u=one;
 const mon=(j)=>dv(sub(pow(b,h+2*j+1),pow(a,h+2*j+1)),f(h+2*j+1));
 for(let j=0;j<90;j++){s=add(s,mul(u,mon(j)));u=dv(mul(u,neg(lambda)),f(j+1))}
 base=add(base,mul(c,s));err=add(err,mul(ab(c),mul(ab(u),mon(90))))}
 return [sub(base,err),add(base,err)]}
const check=(pair,z,type)=>{if(!(type=='upper'?gt(z,pair[1]):gt(pair[0],z)))throw Error("incorrect bound"); return pair.map(([a,b])=>Number(a*10n**15n/b)/1e15)};
const h=poly([1,f(-1)],[3,f(1,3)]);
let rows=[];
for(const [j,l,thresholds] of [[3,one,[f(-499,1e6),f(3692,1e5),f(5317,1e5),f(24,1000),f(208,1000)]],[2,f(76,100),[f(-171,1e5),f(2641,1e5),f(6422,1e5),f(28,1000),f(115,1000)]]]){
 let J=poly([j,neg(dv(l,f(j)))],[j+1,f(1,j+1)]), a=mul(l,f(j+1,j));
 const K=pmul(poly([0,f(18,10)],[1,f(-16,100)]),poly([j,dv(pow(l,2),f(j))],[j+1,mul(l,f(-2,j+1))],[j+2,f(1,j+2)]));
 const settings=[[J,one,zero],[pmul(J,h),one,zero],[K,one,zero],[J,one,a],[pmul(J,pmul(h,h)),f(13,15),a]];
 let intervals=settings.map(([p,r,a],i)=>check(integral(p,r,a,f(4)),thresholds[i],i==2?"lower":"upper"));
 const [,hmax,kmin,jmax,h2max]=thresholds;
 const coeff=add(sub(hmax,mul(f(933,1000),kmin)),mul(f(1,10),add(mul(f(2,3),jmax),mul(f(1,2),h2max))));
 if(!gt(zero,coeff)||!gt(zero,add(thresholds[0],f(12,1e6))))throw Error("negative margin not proved");
 rows.push({j,intervals,linearAtLeastNegative: Number(coeff[0])/Number(coeff[1])});
}
console.log(JSON.stringify(rows,null,2));