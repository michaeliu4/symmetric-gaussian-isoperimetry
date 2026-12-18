// G141 rational replay; no external libraries.
const result = (() => {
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

const t=mono(1,0);
const exactBounds=(P, m, l, r)=>{
const L=con(l,1000), H=con(r-l,1000);
const z=sum(...[...P.p].map(([k,b])=>prod(con(b,P.d),pow(sum(L,prod(H,t)),k/128))));
const out=[];
for(let i=0;i<=m;i++)out.push(sum(...Array.from({length:i+1},(_,j)=>con((z.p.get(j*128)||0n)*coeff(i,j),z.d*coeff(m,j)))));
return out;
};
const ordinary=(P,m,l)=>{const L=con(l,1000);const z=sum(...[...P.p].map(([k,b])=>prod(con(b,P.d),pow(sum(L,t),k/128))));return Array.from({length:m+1},(_,j)=>con(z.p.get(j*128)||0n,z.d))};
const mn=(xs)=>{const v=xs.reduce((a,b)=>(a.p.get(0)||0n)*b.d<=(b.p.get(0)||0n)*a.d?a:b);return {min:Number((v.p.get(0)||0n)*10n**12n/v.d)/1e12,tested:xs.length,strict:(v.p.get(0)||0n)>0n}};
const out={};
const r=con(47,100),u=sub(con(90,100),prod(con(52,100),t)), P=sub(con(1),pow(t,2));
const g=(t)=>prod(con(28),pow(sub(t,r),4)),gp=(t)=>prod(con(112),pow(sub(t,r),3));
out.support=mn(exactBounds(sub(sum(pow(u,3),pow(t,3)),con(38,100)),3,470,725));
for(const hnum of [140,265]){
const h=con(hnum,1000);
const ap=sub(sub(h,prod(t,g(t))),prod(u,g(u)));
out["a"+hnum]=mn(exactBounds(ap,5,470,725));
const D=sum(ap,prod(P,gp(t))), tB=sum(prod(t,ap),g(t));
const F=sub(prod(con(2),D,tB,P),prod(sum(prod(t,D),prod(con(2),pow(t,2),tB)),sum(prod(con(88,100),h),con(6,10000))));
out["H"+hnum]=[[470,540],[540,600],[600,725]].map(([a,b])=>mn(exactBounds(F,13,a,b)));
}
const cov=sub(prod(con(30,100),pow(sub(pow(t,3),con(66,1000)),2)),prod(t,sub(t,pow(t,3)),g(t)));
out.cov=mn(exactBounds(cov,8,470,725));
const tail=sum(prod(sub(con(56,1000),prod(con(195,10000),pow(t,3))),pow(con(314,1000),2)),prod(con(2,100),pow(sub(t,con(1)),4)));
out.tail=[[1000,1400],[1400,1600]].map(([a,b])=>mn(exactBounds(tail,4,a,b))).concat([mn(ordinary(tail,4,1600))]);
return out;
})();
console.log(JSON.stringify(result,null,2));
