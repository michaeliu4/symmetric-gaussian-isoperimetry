// Rebuild the one-variable signs of T141 (141.7) with BigInt rational arithmetic.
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

const s=mono(1,0), q=pow(s,2);
const t=sub(s,con(1)), r=prod(pow(t,2),sum(s,con(1)));
const cuts=[0,50,75,100,125,150,175,200];
const table=[
[100,720,1140,200,0,0],
[150,698,1080,100,14,12],
[200,655,800,100,90,0],
[250,460,0,100,164,55],
[300,420,0,100,215,0],
[400,340,0,100,273,0],
[500,260,0,100,368,0],
[1000,0,0,100,456,0]];
const minRat=(a,b)=>a.p.get(0)*b.d<=b.p.get(0)*a.d?a:b;
const out=[];
for(let row=0;row<table.length;row++){
let xs=table[row], [X,w,th,c,j,err]=xs.map(i=>con(i,1000));
const hs=[Math.max((table[row-1]?.[0]||0)-66,0),xs[0]-66].map(a=>con(a,1000));
const ds=sum(con(138,100),prod(con(185,100),sub(q,con(1))),prod(con(81,10),r),prod(con(65),q,pow(j,2)));
const d1=sum(ds,prod(con(13),q));
const results=[];
for(let n=0;n<cuts.length;n++){
const left=cuts[n],right=cuts[n+1];
const below=left<100, ray=right===undefined;
const e=row===7?con(left<75?75:left<100?68:left<125?58:left<150?47:40,100):err;
let N=below?con(16):sum(pow(q,2),prod(th,q,sub(q,con(1))),prod(con(1,2),pow(th,2),pow(sub(q,con(1)),2)));
let P=below?prod(pow(sum(con(1),q),2),sum(con(3),q)):pow(s,9);
let wN=prod(w,N);
if(row===0&&ray){wN=con(65,100);P=pow(s,5)}
if(row===7){wN=con(0);P=con(1)}
const poly1=sub(prod(sum(prod(con(12,1000),P),wN),ds),prod(pow(sub(con(1),e),2),P));
const test=hs.map(h=>sub(prod(sum(prod(con(40),c,pow(h,2)),below?con(0):prod(con(80,100),pow(t,4)),neg(pow(e,2))),ds,d1),prod(con(40),pow(h,2),q,sum(prod(q,ds),prod(con(45,10000),below?con(1):q,d1)))));
const result=[poly1,...test].map(F=>{
const L=con(left,100),H=ray?con(1):con(right-left,100);
const scaled=sum(...[...F.p].map(([k,c])=>{const i=Math.floor(k/128);if(i>16||k%128)throw Error("degree/variable");return prod(con(c,F.d),pow(sum(L,prod(H,s)),i));}));
const rayDegree=Math.max(...[...scaled.p.keys()].map(k=>Math.floor(k/128))); const co=[...Array.from({length:ray?rayDegree+1:17},(_,k)=>{
if(ray)return con(scaled.p.get(k*128)||0n,scaled.d);
return sum(...Array.from({length:k+1},(_,i)=>con((scaled.p.get(i*128)||0n)*coeff(k,i),scaled.d*coeff(16,i))));
})];
const zero=co.reduce((t,m)=>t+Number(!m.p.get(0)),0);
let min=null;for(const m of co)if(min===null||((m.p.get(0)||0n)*min.d<(min.p.get(0)||0n)*m.d))min=m;
return {min:Number((min.p.get(0)||0n)*10n**9n/min.d)/1e9,nonnegative:(min.p.get(0)||0n)>=0n,zeros:zero,tested:co.length};
});
results.push({left,right,result});
}
out.push({row:row+1,minOne:Math.min(...results.map(x=>x.result[0].min)),minTwo:Math.min(...results.flatMap(x=>x.result.slice(1)).map(x=>x.min)),passed:results.every(z=>z.result.every(v=>v.nonnegative)),results});
}
return out;
})();
if (!result.every(r=>r.passed)) throw Error("a coefficient is negative");
console.log(JSON.stringify(result,null,2));
