console.log((()=>{
const abs = a=>a<0n?-a:a;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n};
const rat=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
const q=s=>{const str=String(s), m=str.match(/^(-?)(\d*)(?:\.(\d+))?$/);if(!m)throw Error(str);const ds=m[3]||"";return rat((m[1]? -1n:1n)*BigInt((m[2]||"0")+ds),10n**BigInt(ds.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>rat(a*c,b*d),div=([a,b],[c,d])=>rat(a*d,b*c),pow=([a,b],n)=>rat(a**BigInt(n),b**BigInt(n)),lt=([a,b],[c,d])=>a*d<b*c,show=([a,b])=>Number(a)/Number(b);
const verify=(x,label)=>{if(!x)throw Error(label)}, max=(a,b)=>lt(a,b)?b:a, min=(a,b)=>lt(a,b)?a:b;

const o=q(1), z=q(0), rootN=10n**22n;
function isq(v){if(v<=1n)return v;let x=1n<<BigInt(Math.ceil(v.toString(2).length/2));for(;;){const y=(x+v/x)>>1n;if(y>=x)return x;x=y}}
function sqrtUp([a,b]){return rat(isq(a*rootN*rootN/b)+1n,rootN)}
function sqrtDown([a,b]){return rat(isq(a*rootN*rootN/b),rootN)}
const Qs=x=>x.split(" ").map(q);
const [p,T,L,kR,Q0,Z0]=Qs(".22 .320 .336 .150 .934 .268");
const capR=add(q(".081"),mul(q(".205"),L));
verify(lt(capR,kR),"R cap");
const v=div(pow(add(sqrtUp(L),sqrtUp(div(kR,q(".9516")))),2),q(2));
const N=div(add(mul(q("2.374"),T),mul(p,add(L,sqrtUp(div(mul(L,kR),q(".9516")))))),q("1.725"));
verify(lt(v,q(".477"))&&lt(N,q(".513")),"variance and shape");
const rc=div(mul(p,T),mul(q(".70"),pow(sub(q(".70"),mul(p,sub(q("1.232"),T))),2)));
verify(lt(rc,q(".40332")),"rank-compression cap");
function test(r){
 const a=mul(div(mul(p,q(".513")),mul(q(".480"),q(".483"))),sub(div(add(q(".483"),mul(p,q(".480"))),q(".70")),r));
 const u=mul(q(".0484"),q(".477"));
 const m=div(add(div(mul(sub(Q0,u),r),q(".84")),div(mul(u,sub(o,r)),q(".16"))),sub(Q0,Z0));
 return add(a,m);
}
const bounds=[test(z),test(q(".40332"))];
verify(lt(bounds[0],q(".62599"))&&lt(bounds[1],q(".99898")),"normal chord");
const [al,be,c,v0,d0]=Qs(".096 .483 .828 .151 .15"), ab=mul(al,be);
const pp=x=>sub(mul(ab,pow(sub(add(c,x),d0),2)),mul(mul(x,sub(c,x)),sub(mul(c,sub(add(al,be),x)),ab)));
const dp=x=>add(sub(mul(q(2),mul(ab,sub(add(c,x),d0))),mul(sub(c,mul(q(2),x)),sub(mul(c,sub(add(al,be),x)),ab))),mul(c,mul(x,sub(c,x))));
const inflection=div(add(c,add(al,be)),q(3));
verify(lt(v0,inflection)&&lt(inflection,be)&&lt(q('.000378'),pp(v0))&&lt(q('-.000495'),dp(v0))&&lt(dp(v0),z)&&lt(z,add(pp(v0),mul(dp(v0),sub(inflection,v0))))&&lt(z,pp(be)),"symmetric lower");
const [tau,B,Lam,rho,D0]=Qs(".154 .04554 .004 .219 1.219"), G=mul(tau,D0);
const rhs=add(sub(add(G,mul(q(".03094"),rho)),mul(Lam,D0)),sqrtUp(mul(q("1.5"),mul(tau,sub(D0,G)))));
verify(lt(div(rhs,add(q(2),sqrtDown(q(2)))),q(".19850")),"mixed support");
verify(lt(sub(G,mul(Lam,pow(D0,2))),q(".184")),"normal projection");
const eta=q(".024255"),addSlope=sub(q(".32704"),q(".23051"));
const rV=add(div(pow(eta,2),q(2)),div(add(mul(mul(eta,addSlope),mul(div(q(".7"),q("1.7")),q(".000085"))),div(mul(sub(pow(add(addSlope,eta),2),pow(eta,2)),q(".0000185")),mul(q(4),pow(q("1.7"),2)))),Lam));
verify(lt(rV,q(".000321")),"mixed remainder");
const lower=sub(sub(sub(q(".3264"),q(".0058")),mul(tau,q(".02681"))),mul(q(2),add(mul(q(".206255"),q(".19850")),sqrtUp(mul(q(".000321"),q(".184"))))));
verify(lt(q(".21921"),lower),"normal support gain");
const gain2=add(o,mul(mul(pow(q(".95446"),2),pow(q("1.015"),2)),rho)),ratio=div(o,mul(sub(o,tau),gain2));
verify(lt(pow(q("1.0979"),2),gain2)&&lt(ratio,q(".981")),"consequences");
return {v:show(v),N:show(N),r:show(rc),chord:bounds.map(show),sym:[show(pp(v0)),show(dp(v0))],covariance:show(div(rhs,add(q(2),sqrtDown(q(2))))),V:show(rV),price:show(lower),gain:show(sqrtDown(gain2)),ratio:show(ratio)};

})());
