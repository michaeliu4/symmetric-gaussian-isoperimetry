// R146: independent exact check of the two scalar inequalities in (146.5).
const result=(() => {
const gc=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const lcm=(a,b)=>a/gc(a,b)*b;
const con=(n,d=1)=>({p:new Map([[0,BigInt(n)]]),d:BigInt(d)});
const mono=(i,j)=>({p:new Map([[128*i+j,1n]]),d:1n});
const plus=(a,b)=>{const d=lcm(a.d,b.d);const p=new Map;for(const [k,v] of a.p)p.set(k,v*(d/a.d));for(const [k,v] of b.p)p.set(k,(p.get(k)||0n)+v*(d/b.d));for(const [k,v] of p)if(!v)p.delete(k);return{p,d}};
const neg=a=>({p:new Map([...a.p].map(([k,v])=>[k,-v])),d:a.d});
const sub=(a,b)=>plus(a,neg(b));
const times=(a,b)=>{const p=new Map;for(const[i,v]of a.p)for(const[j,w]of b.p)p.set(i+j,(p.get(i+j)||0n)+v*w);for(const[k,v]of p)if(!v)p.delete(k);return{p,d:a.d*b.d}};
const prod=(...p)=>p.reduce(times,con(1));
const sum=(...p)=>p.reduce(plus,con(0));
const pow=(a,k)=>{let p=con(1);while(k-->0)p=times(p,a);return p};
const coeff=(a,j)=>{let r=1n;for(let i=1;i<=j;i++)r=r*BigInt(a+1-i)/BigInt(i);return r};
const matrix=(N)=>{const bs=Array.from({length:N+1},(_,i)=>coeff(N,i));const L=bs.reduce(lcm,1n);return {d:L*200n**BigInt(N),v:Array.from({length:N+1},(_,k)=>Array.from({length:k+1},(_,i)=>(L/bs[i])*coeff(k,i)*117n**BigInt(i)*200n**BigInt(N-i)))}};
const box=(P,M,N)=>{const A=matrix(M),B=matrix(N);const entries=[...P.p].map(([k,v])=>[Math.floor(k/128),k%128,v]); if(entries.some(([i,j])=>i>M||j>N))throw Error("underapprox degree");
let min=null, minpos=null,total=0;
for(let k=0;k<=M;k++)for(let l=0;l<=N;l++){let v=0n;for(const [i,j,w]of entries)if(i<=k&&j<=l)v+=w*A.v[k][i]*B.v[l][j];if(min===null||v<min){min=v;minpos=[k,l]}total++}const den=P.d*A.d*B.d;
return {positive:min>0n,minimum:Number(min*10000000000n/den)/10000000000,where:minpos,total}};

const t=mono(1,0), output=[];
for(const negative of [false,true]){
 const z=negative?neg(t):t,z2=pow(z,2),L=prod(sub(con(1),z),sum(con(1),prod(con(-1,2),z2),prod(con(3,8),pow(z,4))));
 const numer=sum(prod(con(-4),z,pow(sum(con(1),z),2)),prod(con(-4),sub(L,con(1)),pow(sub(con(1),z),2),sum(con(1),z2)));
 if([...numer.p.keys()].some(k=>k<256))throw Error("not divisible");
 const base=sum({p:new Map([...numer.p].map(([k,v])=>[k-256,v])),d:numer.d},prod(con(-4,10),sum(con(1),z2)));
 const den=negative?sub(con(1),pow(z,4)):con(1);
 const h=sum(prod(den,sum(con(38,10),prod(con(-2,3),z2),prod(con(9,10),z))),negative?prod(con(3,10),pow(z,5)):con(0));
 const F=sum(prod(pow(den,2),base),prod(con(20,19),pow(sum(con(1),z2),2),pow(h,2)));
 const degree=negative?16:8;
 const co=Array.from({length:degree+1},(_,k)=>sum(...[...F.p].filter(([j,v])=>(j/128)<=k).map(([j,v])=>prod(con(v*coeff(k,j/128),F.d*coeff(degree,j/128)),pow(con(2,3),j/128)))));
 const min=co.reduce((a,b)=>a.p.get(0)*b.d<=b.p.get(0)*a.d?a:b);
 output.push({negative,degree,minimum:Number(min.p.get(0)*10n**12n/min.d)/1e12,strict:min.p.get(0)>0,tested:co.length});
}
return output;
})();
if(!result.every(x=>x.strict))throw Error("negative coefficient");
console.log(JSON.stringify(result,null,2));
