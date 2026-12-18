console.log((()=>{
const abs = a=>a<0n?-a:a;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n};
const rat=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
const q=s=>{const str=String(s), m=str.match(/^(-?)(\d*)(?:\.(\d+))?$/);if(!m)throw Error(str);const ds=m[3]||"";return rat((m[1]? -1n:1n)*BigInt((m[2]||"0")+ds),10n**BigInt(ds.length))};
const add=([a,b],[c,d])=>rat(a*d+c*b,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>rat(a*c,b*d),div=([a,b],[c,d])=>rat(a*d,b*c),pow=([a,b],n)=>rat(a**BigInt(n),b**BigInt(n)),lt=([a,b],[c,d])=>a*d<b*c,show=([a,b])=>Number(a)/Number(b);
const verify=(x,label)=>{if(!x)throw Error(label)}, max=(a,b)=>lt(a,b)?b:a, min=(a,b)=>lt(a,b)?a:b;

const one=q(1),two=q(2),T0=pow(q("1.7"),2),E0=q(".01"),E1=pow(q(".207"),2);
function t21(e){
  let x=q("1.3784");
  for(let j=1;j<=20;j++)x=mul(x,div(add(q("1.33"),mul(q(2*j),e)),sub(one,div(q(".0484"),q(8*j)))));
  return x;
}
const tLo=t21(E0),tHi=t21(E1), eR=max(div(tLo,E0),div(tHi,E1));
verify(lt(tLo,q(7496))&&lt(tHi,q(7778000)),"radial moment");
const tails=[];
for(const k of [1,2]){
  const ti=div(mul(q(21),T0),q(21-k)), M=div(pow(sub(ti,T0),k),pow(ti,21));
  tails.push(mul(tHi,M));
  if(k===2){tails.push(mul(eR,M));}
}
const [f1,f2,f2e]=tails;
for(let j=0;j<3;j++)verify(lt(tails[j],q([".000085",".0000185",".000431"][j])),"bound "+j);
const f=["0",".182",".035",0,".07"].map(q),w=[one,...f.slice(1).map(neg)],D=q(".32704"),K=q(".23051"),p1=q("1.7");
const deriv=a=>a.slice(1).map((u,j)=>mul(u,q(j+1))),pp=(a,b)=>Array.from({length:a.length+b.length-1},(_,i)=>a.reduce((s,x,j)=>i-j>=0&&i-j<b.length?add(s,mul(x,b[i-j])):s,q(0))),pa=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]||q(0),b[i]||q(0))),sc=(a,t)=>a.map(x=>mul(x,t));
const v=pa(w,pp([one,one],deriv(w)));
const H=pa(sc(pp(w,w),two),sc(pp(v,v),neg(one)));
function choose(n,k){if(k<0||k>n)return q(0);let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return rat(z)}
function powerToInterval(a,l,r){const d=sub(r,l);return a.map((_,j)=>a.slice(j).reduce((s,x,i)=>add(s,mul(x,mul(choose(i+j,j),mul(pow(l,i),pow(d,j))))),q(0)))}
function bern(a,l,r){
  const p=powerToInterval(a,l,r),n=a.length-1;
  return p.map((_,k)=>p.slice(0,k+1).reduce((s,x,j)=>add(s,mul(x,div(choose(k,j),choose(n,j)))),q(0)));
}
const x1=bern(H,q(0),q(".25")).reduce(min), x2=bern(H,q(".25"),q(".7")).reduce(min);
verify(lt(q("1.32649"),x1)&&lt(q("1.32667"),x2),"polynomial signs");
const tailPrice=div(mul(pow(D,2),q(".000431")),mul(two,q(".004")));
const vPrice=add(div(pow(K,2),two),div(add(mul(mul(K,sub(D,K)),mul(div(q(".7"),p1),q(".000085"))),div(mul(sub(pow(D,2),pow(K,2)),q(".0000185")),mul(q(4),T0))),q(".004")));
verify(lt(tailPrice,q(".0058"))&&lt(vPrice,q(".02681")),"tilt tail price");
const zz=mul(q(".17204"),q(".02681"));
const rho0=q(".168"), good=sub(sub(sub(q(".3264"),q(".0058")),zz),q(".1691"));
verify(lt(q(0),good)&&lt(mul(q(4),mul(zz,add(one,rho0))),pow(good,2)),"regression lower");
const den=mul(sub(one,q(".17204")),add(one,mul(rho0,pow(q(".9516"),2))));
verify(lt(div(one,den),q("1.05")),"ratio");
return {radial:[tLo,tHi,...tails].map(show),polynomial:[x1,x2].map(show),tailPrice:show(tailPrice),VOverLambda:show(vPrice),ratio:show(div(one,den))};

})());
