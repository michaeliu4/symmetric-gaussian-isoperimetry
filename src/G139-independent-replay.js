// Independent exact-integer Bernstein expansion of G139.
const results = (() => {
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
const t=mono(1,0), y=mono(0,1), z=pow(t,2), p0=sub(con(1),z), one=con(981,1000);
const result=[];
for(const row of [1,2]){
for(const m of row===1?[630,642]:[0])for(const sign of [-1,1])for(const endpoint of ["lower","upper"]){
const k=row===1?con(15,8):con(127,73), eta=row===1?con(-7,8):con(2), d=row===1?con(sign*22,100):con(sign*12,100);
const c2=row===1?con(2670,m):con(234,100),c8=row===1?con(60000,m):con(34);
const C=(v)=>sum(prod(c2,pow(v,2)),prod(c8,pow(v,8)));
const q=(v)=>sum(prod(con(3),c2,pow(v,2)),prod(con(9),c8,pow(v,8)));
const ct=C(t), cy=C(y);
const bPoly=i=>sum(...Array.from({length:i+1},(_,j)=>mono(i-j,j)));
const B=sum(prod(c2,bPoly(2)),prod(c8,bPoly(8)));
const a=endpoint==="lower"?(row===1?con(35,1000):con(54,100)):sub(one,prod(z,ct));
const L=sub(prod(con(2),sum(one,prod(p0,ct)),p0),k);
const D=sum(a,q(t)), Ey=sum(prod(con(3),a),q(y),prod(con(2),B));
const A0=sub(sub(prod(d,t),prod(con(2),a)),prod(sub(con(3),prod(eta,con(1,2))),ct));
const Ry=sum(prod(con(2),sub(B,ct)),prod(sub(prod(eta,con(1,2)),con(1)),cy),prod(d,y));
const Hy=sub(sub(B,ct),prod(p0,cy));
const E0=sum(prod(con(3),a),prod(con(2),ct)), Q=sum(prod(z,E0),prod(p0,D)), U=prod(z,A0);
const J0=sub(prod(L,Q),prod(z,p0,pow(A0,2)));
const rem=sub(sum(prod(con(2),Hy,pow(Q,2),Ey),prod(pow(U,2),E0,Ey)),pow(sub(prod(Ry,Q),prod(U,E0)),2));
if([...rem.p].some(([k,v])=>k%128===0&&v))throw Error("division not exact");
const div={p:new Map([...rem.p].map(([k,v])=>[k-1,v])),d:rem.d};
const P=sum(prod(J0,Q,Ey),prod(sub(con(1,5),pow(t,3)),div));
result.push({row,m,sign,endpoint,j:box(J0,22,0),p:box(P,44,15)});
}}
return result;
})();
if (!results.every(r=>r.j.positive&&r.p.positive)) throw Error("nonpositive Bernstein coefficient");
console.log(JSON.stringify(results,null,2));
