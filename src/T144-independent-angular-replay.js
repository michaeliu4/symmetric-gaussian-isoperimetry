// Independent integer Bernstein replay of T144 angular support and Codazzi signs.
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

const t=mono(1,0),r=pow(t,2), z=sum(con(65,1000),prod(con(865,1000),t));
const box=(P,N,L,H)=>{
  const left=con(L,100000), span=con(H-L,100000), v=sum(...[...P.p].map(([j,a])=>prod(con(a,P.d),pow(sum(left,prod(span,t)),j/128))));
  const parts=Array.from({length:N+1},(_,i)=>sum(...[...v.p].filter(([j,a])=>j/128<=i).map(([j,a])=>con(a*coeff(i,j/128),v.d*coeff(N,j/128)))));
  const min=parts.reduce((a,b)=>(a.p.get(0)||0n)*b.d<=(b.p.get(0)||0n)*a.d?a:b);
  return {min:Number((min.p.get(0)||0n)*10n**12n/min.d)/1e12,positive:(min.p.get(0)||0n)>0n,tested:N+1}
};
const deg=P=>Math.max(...P.p.keys())/128;
const rows=[
['A',0,83700,con(1),con(237,1000),0,[[720,850]]],
['B',83660,94870,con(810,1000),con(28,100),700,[[860,927]]],
['C',94868,97878,con(745,1000),con(34,100),900,[[1400,962],[850,948]]],
['D',97877,100000,con(680,1000),con(0),0,[[1600,947],[850,987]]],
['E',97877,100000,con(725,1000),con(0),0,[[1600,923],[850,935]]],
['F',0,100000,con(465,1000),con(0),0,[[1300,1206],[800,1280]]]
];
const out=[];
for(const [row,L,H,p,k0,r0,cases] of rows){
const T=sub(p,prod(k0,sub(r,con(r0,1000))));
if("BCD".includes(row)){
 const x=row==="D"?con(725,1000):T;
 const P=sub(pow(sub(z,prod(con(65,1000),x)),2),prod(con(1573775,1000000),sub(con(1),pow(x,2))));
 out.push({row,support:box(P,deg(P),L,H),zT:box(sub(prod(z,x),con(65,1000)),deg(prod(z,x)),L,H)});
}
for(const [cs,ks] of cases){
 const eta=prod(t,con(cs,1000)),k=con(ks,1000);
 let P=sum(prod(con(3),pow(sub(con(1),prod(eta,sum(z,prod(con(13,100),T)),con(1,3))),2)),prod(sum(con(1),prod(con(2),pow(T,2))),sum(prod(con(2),eta,z),con(-1),neg(prod(con(158645,100000),pow(eta,2),con(1,3))),neg(prod(k,r)))));
 if(row==="A"){if([...P.p.keys()].some(j=>j<256))throw Error("first two terms not zero");P={p:new Map([...P.p].map(([j,a])=>[j-256,a])),d:P.d}}
 out.push({row,cs,ks,margin:box(P,deg(P),L,H)});
}
}
return out;
})();
console.log(JSON.stringify(result,null,2));
