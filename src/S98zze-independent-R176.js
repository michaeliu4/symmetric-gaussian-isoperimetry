console.log((()=>{
const abs = a=>a<0n?-a:a;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n};
const rat=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
const q=s=>{const str=String(s), m=str.match(/^(-?)(\d*)(?:\.(\d+))?$/);if(!m)throw Error(str);const ds=m[3]||"";return rat((m[1]? -1n:1n)*BigInt((m[2]||"0")+ds),10n**BigInt(ds.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>rat(a*c,b*d),div=([a,b],[c,d])=>rat(a*d,b*c),pow=([a,b],n)=>rat(a**BigInt(n),b**BigInt(n)),lt=([a,b],[c,d])=>a*d<b*c,show=([a,b])=>Number(a)/Number(b);
const verify=(x,label)=>{if(!x)throw Error(label)}, max=(a,b)=>lt(a,b)?b:a, min=(a,b)=>lt(a,b)?a:b;

const one=q(1),zero=q(0);
const to=arg=>arg instanceof Map?arg:new Map([[0,Array.isArray(arg)?arg:q(arg)]]);
function pls(...ps){const out=new Map();for(let p of ps)for(const [i,c] of to(p))out.set(i,add(out.get(i)||zero,c));return out}
function times(...ps){let out=new Map([[0,one]]);for(let p of ps){const n=new Map();for(const [i,c] of out)for(const [j,d] of to(p))n.set(i+j,add(n.get(i+j)||zero,mul(c,d)));out=n};return out}
const minus=(a,b)=>pls(a,times(-1,b)), sq=a=>times(a,a);
const b=new Map([[32,one]]), y=new Map([[1,one]]), C=div(q("2.659"),q("5.888")), A=q(".368"), G=q(".489"), L=q("1.05"), T=q(".320");
const J=pls(".10766",times(".02680",y));
const den=sub(sub(one,C),mul(L,add(q(".10766"),mul(q(".02680"),q(".665")))));
const margin=sub(mul(T,den),mul(A,add(q(".330"),mul(q(".0484"),q(".665")))));
verify(lt(q(".41664"),den)&&lt(q(".0000427"),margin),"small y");
const cuts=[".665",".72",".75",".77",".80",".89","1"].map(q);
function ch(n,k){if(k>n||k<0)return zero;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n+1-j)/BigInt(j);return rat(z)}
function trans(n,l,h){
 const v=sub(h,l);
 return Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,d)=>Array.from({length:Math.min(i,d)+1},(_,k)=>mul(mul(ch(d,k),div(ch(i,k),ch(n,k))),mul(pow(l,d-k),pow(v,k)))).reduce(add,zero)));
}
const bx=trans(7,q(".20"),q(".22"));
function lower(p,l,h){
 const by=trans(8,l,h);let low=null;
 for(let i=0;i<=7;i++)for(let j=0;j<=8;j++){
   let v=zero;for(const [k,c] of p){if(!c[0])continue;const m=k>>5,n=k%32;verify(m<=7&&n<=8,"unexpected degree");v=add(v,mul(c,mul(bx[i][m],by[j][n])));}
   low=low===null?v:min(low,v);
 }
 return low;
}
let out1=one,out2=one;
for(let i=0;i<cuts.length-1;i++){
 const low=cuts[i], high=cuts[i+1], w=lt(low,q(".80"))?minus("1.33",times("1.08",y)):times("2.375",minus(1,y));
 const e=times(pls(div(one,G),b),sq(minus(1,w)));
 const eps=times(pls(1,times(b,y)),minus(times(div(one,G),y),1),sq(w));
 const D=pls(1,times(2,w,minus(times(div(one,G),y),1)),times(sq(w),minus(1,times(pls(2,times(b,y)),div(one,G),y))));
 const C1=sq(pls(1,times(G,b)));
 const J1=pls(times(C1,D),times(e,minus(y,G),pls(2,times(b,pls(G,y)))));
 const K=minus(C1,times("1.161",sq(b),J1));
 for(const om of [q(".597"),q(".76")]){
  const E0=minus(minus(1,y),times(".118",sq(b)));
  const f=times(C1,pls(times(eps,minus(1,times(sq(b),y))),times(e,pls(1,times(b,div(one,om))),E0)));
  const Q=pls(times(C1,minus(times(D,sq(b)),times(b,e,div(one,om)))),times(J1,sq(b),minus("2.36",times("1.161",sq(b)))));
  for(const ell of [zero,L]){
   const P1=minus(times(sub(one,C),K),times(ell,pls(times(A,Q),times(J,K))));
   out1=min(out1,lower(P1,low,high));
   out2=min(out2,lower(minus(times(T,P1),times(A,f)),low,high));
  }
 }
}
verify(lt(q(".45569"),out1)&&lt(q(".00018947"),out2),"large y");
return {smallY:[show(den),show(margin)],largeY:[show(out1),show(out2)]};

})());
