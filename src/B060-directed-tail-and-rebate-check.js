
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(v,d)=>{if(d!==undefined){if(d<0n){v=-v;d=-d;}const g=gcd(v,d);return [v/g,d/g];}const [a,b=""]=String(v).split(".");return q(BigInt(a+b),10n**BigInt(b.length));};
const z=q(0),one=q(1),ad=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mu=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],pw=(a,k)=>q(a[0]**BigInt(k),a[1]**BigInt(k)),fx=x=>Number(x[0])/Number(x[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const c=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};


const sub=(a,b)=>ad(a,neg(b));
function expBd(x,n=48){
 let term=one,sum=term;for(let i=1;i<=n;i++){term=div(mu(term,x),q(i));sum=ad(sum,term);}
 const h=div(mu(term,x),q(n+1));return [sum,ad(sum,div(h,sub(one,div(x,q(n+2)))))];
}
const num=b=>Array.isArray(b)?b:q(b);
function lt(a,b){if(cmp(a,num(b))>=0n)throw Error("upper check "+b+": "+a);return Number((a[0]*10n**15n)/a[1])/1e15;}
function gt(a,b){if(cmp(a,num(b))<=0n)throw Error("lower check "+b+": "+a);return Number((a[0]*10n**15n)/a[1])/1e15;}
const wc=q(".09374"),r=q(".94280"),eta=q(".96125");
lt(pw(r,2),q(8n,9n));lt(sub(one,mu(eta,r)),wc);
const M8=mu(mu(q(81),pw(wc,6)),expBd(mu(q(8),sub(one,wc)))[1]);
const M9=mu(mu(q(100),pw(q(".09"),7)),expBd(q("8.19"))[1]);
const t0=q("2.26568"),e=q(".38"),y=sub(t0,e);
lt(mu(q(8),pw(mu(q("1.2"),t0),2)),pw(q("7.69"),2));
const Et=div(one,mu(y,expBd(div(sub(pw(y,2),pw(e,2)),q(2)))[0]));
const cols=[[".5",".7",".000168"],[".7",".9",".000297"],[".9","1.1",".000328"],["1.1","1.3",".000255"]];
const four=cols.map(([l,r,c0])=>{
const v=q(r),u=q(l),lo=mu(q(".8"),u),hi=mu(q("1.2"),v),p1=ad(one,mu(mu(q(".8"),q(".354")),hi)),p2=ad(one,mu(mu(q(".8"),q(".708")),hi)),D=mu(pw(p1,2),p2);
const del=mu(div(pw(lo,4),q(4)),sub(div(one,D),q(".125")));
const en=ad(mu(q("1.22"),pw(v,2)),mu(e,v));
const ll=div(mu(del,sub(v,u)),mu(ad(one,div(pw(hi,4),q(32))),expBd(en)[1]));
return gt(ll,c0);
});

const largeCols=[[".6",".9",".001065"],[".9","1.2",".001927"],["1.2","1.5",".001753"],["1.5","1.8",".000957"]];
const large=largeCols.map(([l,r,c0])=>{
  const u=q(l),v=q(r),D=mu(pw(ad(one,mu(mu(q(".8"),q(".354")),v)),2),ad(one,mu(mu(q(".8"),q(".708")),v)));
  const d=mu(div(pw(u,4),q(4)),sub(div(one,D),q(".125")));
  const e0=ad(mu(div(ad(one,div(one,q("1.44"))),q(2)),pw(v,2)),div(mu(q(".38"),v),q("1.2")));
  return gt(div(mu(sub(v,u),d),mu(ad(one,div(pw(v,4),q(32))),expBd(e0)[1])),c0);
});
lt(mu(mu(mu(q(".078"),q(".81")),q(".35356")),div(expBd(div(pw(q(".38"),2),q(2)))[1],q(16))),".001501");
console.log(JSON.stringify({M8:lt(M8,".078"),M9:lt(M9,".018"),tail:lt(Et,".097"),four,large},null,2));
