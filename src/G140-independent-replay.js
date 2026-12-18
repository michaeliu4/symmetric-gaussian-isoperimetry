// Rebuild G140 low-node quintic transforms with exact BigInt rational arithmetic.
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

const t=mono(1,0),v=mono(0,1),T=sub(t,con(1));const g=sum(con(1),prod(con(770,1000),T),prod(con(340,1000),pow(T,2)));const l=con(365,1000),w=prod(T,sum(con(1),prod(v,t)));
const divByTminusOne=(A)=>{const orig=new Map(A.p),q=new Map();const n=Math.max(...[...orig.keys()].map(k=>Math.floor(k/128)));for(let i=n;i>=1;i--)for(let j=0;j<=2;j++){const cur=orig.get(i*128+j)||0n;if(cur){q.set((i-1)*128+j,cur);orig.set((i-1)*128+j,(orig.get((i-1)*128+j)||0n)+cur)}}for(let j=0;j<=2;j++)if(orig.get(j))throw Error("Division not exact");return {p:q,d:A.d}};
const vBern=(i,j)=>sum(...Array.from({length:Math.min(i,j)+1},(_,h)=>prod(con(coeff(i,h)*coeff(j,h),coeff(2,h)),pow(con(1987,2000),i-h),pow(con(13,2000),h))));
const cases=[];
for (const right of [false,true])for(const D of [con(998,1000),con(1003,1000)]){
const B0=right?prod(con(8),t):sum(con(1),prod(con(7),t));
const N=right?sum(con(7),t):con(8);
const a=prod(w,sub(prod(B0,D),prod(g,sum(prod(sub(D,prod(l,v)),N),prod(l,v,pow(t,2),B0)))));
const F=sum(divByTminusOne(divByTminusOne(a)),prod(g,B0,sum(prod(con(98,100),v),prod(pow(v,2),pow(t,2)),neg(prod(con(14,1000),sum(con(1),t))),neg(prod(con(40,100),pow(T,2))))));
const out=[];
for(let k=0;k<=5;k++){let values=[];for(let u=0;u<=2;u++){
let x=con(0);
for(const [key,c] of F.p){const i=Math.floor(key/128),j=key%128;
if(i>5||j>2)throw Error("unexpected degree");
const a=right?i:5-i;
if(k<=a)x=plus(x,prod(con(c*coeff(a,k),F.d),vBern(j,u)));
}
values.push(x);
}
const min=values.reduce((a,b)=>a.p.get(0)*b.d<=b.p.get(0)*a.d?a:b);out.push(Number(min.p.get(0)*10n**9n/min.d)/1e9);
}
cases.push({right,D:D.p.get(0).toString(),out});
}
return cases;
})();
console.log(JSON.stringify(result,null,2));
