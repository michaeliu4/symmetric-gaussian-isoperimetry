console.log((()=>{
const abs = a=>a<0n?-a:a;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n};
const rat=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
const q=s=>{const str=String(s), m=str.match(/^(-?)(\d*)(?:\.(\d+))?$/);if(!m)throw Error(str);const ds=m[3]||"";return rat((m[1]? -1n:1n)*BigInt((m[2]||"0")+ds),10n**BigInt(ds.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>rat(a*c,b*d),div=([a,b],[c,d])=>rat(a*d,b*c),pow=([a,b],n)=>rat(a**BigInt(n),b**BigInt(n)),lt=([a,b],[c,d])=>a*d<b*c,show=([a,b])=>Number((a*10n**16n)/b)/1e16;
const verify=(x,label)=>{if(!x)throw Error(label)}, max=(a,b)=>lt(a,b)?b:a, min=(a,b)=>lt(a,b)?a:b;

const o=q(1), z=q(0), rootN=10n**22n;
function isq(v){if(v<=1n)return v;let x=1n<<BigInt(Math.ceil(v.toString(2).length/2));for(;;){const y=(x+v/x)>>1n;if(y>=x)return x;x=y}}
function sqrtUp([a,b]){return rat(isq(a*rootN*rootN/b)+1n,rootN)}
function sqrtDown([a,b]){return rat(isq(a*rootN*rootN/b),rootN)}
const Qs=x=>x.split(" ").map(q);


const rows=[
 [".01",".105","1.0478","1.077"],
 [".02",".167","1.0751","1.023"],
 [".035",".194","1.0868","1.001"],
 [".05",".205","1.0916",".992"],
 [".075",".213","1.0952",".986"]
];
const P=q(".22"),tau=q(".154"),K=q(".23051"),D=q(".32704"),A0=q(".206255"), eta=sub(K,A0),t0=q("2.89");
const one=q(1),two=q(2);
function moments(e){let x=q("1.3784");for(let j=1;j<=20;j++)x=mul(x,div(add(q("1.33"),mul(q(2*j),e)),sub(one,div(q(".0484"),q(8*j)))));return x}
const mz={};
for(const k of [1,2]){const t=div(mul(q(21),t0),q(21-k));mz[k]=div(pow(sub(t,t0),k),pow(t,21))}
let out=[];
for(const [s,rr,gg,ee] of rows){
 const L=q(s),rho=q(rr),a=mul(P,sub(sub(one,div(L,q("1.787"))),mul(q(".118"),q(".04")))),E=pow(a,2),B=mul(P,a),lam=mul(q(".04"),L);
 const mom=moments(E),R2=max(div(mom,E),div(moments(q(".01")),q(".01")));
 const t1=mul(mom,mz[1]),t2=mul(mom,mz[2]),t2e=mul(R2,mz[2]);
 const h=div(mul(pow(D,2),t2e),mul(two,lam));
 const Vv=(r,sl)=>add(div(pow(r,2),two),div(add(mul(mul(r,sl),mul(q(7),div(t1,q(17)))),div(mul(sub(pow(add(sl,r),2),pow(r,2)),t2),mul(q(4),t0))),lam));
 const V=Vv(K,sub(D,K)),Vr=Vv(eta,sub(D,K));
 const d=add(one,rho),G=mul(tau,d),sig=sub(B,mul(q(".073"),q(".20")));
 const dig=sub(add(G,mul(sig,rho)),mul(lam,d));
 verify(lt(dig,q(".25"))&&lt(z,sub(add(tau,sig),lam)),"d sign");
 verify(lt(mul(q("1.5"),tau),mul(q(4),sub(one,tau))),"Gamma monotonic");
 const angle=div(add(dig,sqrtUp(mul(q("1.5"),mul(tau,sub(d,G))))),add(q(2),sqrtDown(q(2))));
 const g=sub(G,lam);
 const phi=sub(sub(sub(q(".3264"),h),mul(tau,V)),mul(two,add(mul(A0,angle),sqrtUp(mul(Vr,g)))));
 verify(lt(rho,phi),"normal lower price");
 const gain=add(one,mul(rho,mul(pow(sub(one,B),2),pow(q("1.015"),2))));
 verify(lt(pow(q(gg),2),gain),"direction");
 const ell=div(one,mul(sub(one,tau),gain));verify(lt(ell,q(ee)),"exterior ratio");
 out.push({L:s,a:show(a),h:show(h),V:show(V),Vr:show(Vr),rho:rr,rhoMargin:show(sub(phi,rho)),gain:show(sqrtDown(gain)),ell:show(ell)});
}
return out;

})());
