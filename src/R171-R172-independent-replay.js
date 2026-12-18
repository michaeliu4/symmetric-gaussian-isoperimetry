// Rebuild R171–172 ODE coefficients with JavaScript BigInt, independently of the author SymPy.
const result = (() => {
const shifts=[1,64,4096,8192,16384];
const variable=shifts.map(k=>({p:new Map([[k,1n]]),d:1n}));
const gc=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0?-a:a};
const lcm=(a,b)=>a/gc(a,b)*b;
const con=(n,d=1)=>({p:new Map([[0,BigInt(n)]]),d:BigInt(d)});
const plus=(a,b)=>{const d=lcm(a.d,b.d), p=new Map;for(const[k,v]of a.p)p.set(k,v*(d/a.d));for(const[k,v]of b.p)p.set(k,(p.get(k)||0n)+v*(d/b.d));for(const[k,v]of p)if(!v)p.delete(k);return{p,d}};
const neg=a=>({p:new Map([...a.p].map(([k,v])=>[k,-v])),d:a.d});
const sub=(a,b)=>plus(a,neg(b));
const times=(a,b)=>{const p=new Map;for(const[i,v]of a.p)for(const[j,w]of b.p)p.set(i+j,(p.get(i+j)||0n)+v*w);for(const[k,v]of p)if(!v)p.delete(k);return{p,d:a.d*b.d}};
const prod=(...p)=>p.reduce(times,con(1));
const sum=(...p)=>p.reduce(plus,con(0));
const pow=(a,k)=>{let p=con(1);while(k-->0)p=times(p,a);return p};
const dt=a=>({p:new Map([...a.p].filter(([k,v])=>k%64).map(([k,v])=>[k-1,BigInt(k%64)*v])),d:a.d});
const C=(a,j)=>{if(j>a||j<0)return 0n;let r=1n;for(let i=1;i<=j;i++)r=r*BigInt(a+1-i)/BigInt(i);return r};
const mat=(N,L,H,M=N)=>{
  const need=Array.from({length:N+1},(_,i)=>C(N,i));const piv=need.reduce(lcm,1n);
  const h=BigInt(H[0]),l=BigInt(L[0]),div=BigInt(H[1]); if(L[1]!==H[1])throw Error("interval denominators");
  return {d:piv*div**BigInt(M),v:Array.from({length:N+1},(_,i)=>Array.from({length:M+1},(_,j)=>div**BigInt(M-j)*Array.from({length:Math.min(i,j)+1},(_,k)=>C(i,k)*C(j,k)*(piv/need[k])*l**BigInt(j-k)*h**BigInt(k)).reduce((a,b)=>a+b,0n)))};
};
const [t,r,A,B,e]=variable;
const lam=sub(con(1),r),p=sum(con(1),prod(lam,pow(t,2))),f=sub(t,con(1)),w=prod(f,sum(con(1),prod(lam,t)));
const out=[];
const minimum=(a,b)=>a<b?a:b;
for(const quartic of [false,true]){
const g=quartic?sum(con(1),prod(con(785,1000),f),prod(con(320,1000),pow(f,2)),prod(con(-82,1000),pow(f,3)),prod(con(-30,1000),pow(f,4))):sum(con(1),prod(con(785,1000),f),prod(con(330,1000),pow(f,2)));
const G=sub(prod(dt(w),g),prod(w,dt(g)));
const N=sum(neg(prod(A,lam,t,sum(prod(con(2),t,G,g),prod(pow(t,2),p,sub(prod(dt(G),g),prod(con(2),G,dt(g))))))),prod(sum(pow(p,2),prod(r,t,sub(prod(lam,pow(t,2)),con(1)))),p,g,G),prod(lam,t,pow(p,2),pow(g,2),w),prod(lam,t,sum(prod(B,p),prod(con(2),r,t)),sub(w,prod(e,g)),pow(g,2)));
const H=sub(prod(N,sum(prod(sum(p,prod(con(4),lam,pow(t,2))),g),prod(con(3),t,p,dt(g)))),prod(dt(N),t,p,g));
const entries=[...H.p].map(([k,v])=>{
const tag=k>>12;const tg=[0,1,2,-1,3,-1,4][tag];
if(tg===undefined||tg<0)throw Error("coefficient grouping");
return [k%64,Math.floor(k/64)%64,tg,v]});
const rmat=mat(5,[0,2000],[39,2000]);
const cuts=quartic?[0,1,2,3]:[0,4];
for(const i of cuts){
 const ray=i===4,degree=quartic?22:ray?13:16;
 const m=mat(degree,[quartic?i:0,quartic?4:1],[1,quartic?4:1]);
 if(ray){m.d=1n;m.v=Array.from({length:degree+1},(_,k)=>Array.from({length:degree+1},(_,j)=>C(j,k)))}
 let min=null,where=null;
 for(let k=0;k<=degree;k++)for(let j=0;j<=5;j++){
   const vals=[0n,0n,0n,0n,0n];
   for(const [a,b,c,d]of entries)vals[c]+=m.v[k][a]*rmat.v[j][b]*d;
   const [z,dq,db,de,dbe]=vals;
   const v=z*400000000n+minimum(0n,9n*dq)*4000000n
        +16900n*(minimum(0n,db)*100n+minimum(0n,minimum(-6n*dbe,2n*dbe)))
        +minimum(-6n*de,2n*de)*4000000n;
   if(min===null||v<min){min=v;where=[k,j]}
 }
 const den=400000000n*H.d*m.d*rmat.d;
 out.push({quartic,interval:i,minimum:Number(min*10n**12n/den)/1e12,positive:min>0n,where,tested:(degree+1)*6});
}
}
return out;
})();
if (!result.every(r=>r.positive)) throw Error("nonpositive Bernstein coefficient");
console.log(JSON.stringify(result,null,2));
