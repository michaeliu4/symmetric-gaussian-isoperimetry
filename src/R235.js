
// R235. Convexified χ-dependent multiplier and negative trace skew. Adapted from R225 and R226.
let P=(N,d=1n)=>({N,d:BigInt(d)}),sc=x=>{if(x.N)return x;let t=String(x),n=t.indexOf('.')<0?0:t.length-1-t.indexOf('.');return P([[BigInt(t.replace('.',''))]],10n**BigInt(n))},mul=(...args)=>args.map(sc).reduce(({N,d},{N:M,d:e})=>{let C=Array.from({length:N.length+M.length-1},()=>Array(N[0].length+M[0].length-1).fill(0n));for(let i=0;i<N.length;i++)for(let j=0;j<N[i].length;j++)if(N[i][j])for(let k=0;k<M.length;k++)for(let l=0;l<M[k].length;l++)C[i+k][j+l]+=N[i][j]*M[k][l];return P(C,d*e)}),inv=x=>{let {N,d}=sc(x);return P([[d]],N[0][0])},div=(a,b)=>mul(a,inv(b)),GCD=(a,b)=>b?GCD(b,a%b):a,add=(...args)=>args.map(sc).reduce(({N,d},{N:M,d:e})=>{let g=GCD(d,e),C=Array.from({length:Math.max(N.length,M.length)},()=>Array(Math.max(N[0].length,M[0].length)).fill(0n));for(let i=0;i<C.length;i++)for(let j=0;j<C[i].length;j++)C[i][j]=(N[i]?.[j]??0n)*(e/g)+(M[i]?.[j]??0n)*(d/g);return P(C,d*(e/g))}),neg=x=>mul(-1,x),sq=x=>mul(x,x),B=P([[0n],[1n]]),Y=P([[0n,1n]]),comb=(n,k)=>k<0||k>n?0n:k?BigInt(n)*comb(n-1,k-1)/BigInt(k):1n,T=(n,l,r)=>{let a=sc(l),b=add(sc(r),-l),h=a.d*b.d,A=a.N[0][0]*b.d,D=b.N[0][0]*a.d,m=Array.from({length:n+1},(_,i)=>comb(n,i)).reduce((a,b)=>a*b/GCD(a,b));return [Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,k)=>{let s=0n;for(let j=0;j<=k;j++)s+=comb(k,j)*A**BigInt(k-j)*D**BigInt(j)*comb(i,j)*(m/comb(n,j));return s*h**BigInt(n-k)})),m*h**BigInt(n)]},cache={},transform=(n,l,r)=>cache[[n,l,r]]??=T(n,l,r),bounds=(pol,a,b,c=0,d=1,n=10,m=10)=>{let {N,d:g}=sc(pol);if(N.length>n+1||N[0].length>m+1) throw Error('degree');let [X,h]=transform(n,a,b),[Y,k]=transform(m,c,d),min;for(let x of X){let z=Array(N[0].length).fill(0n);for(let i=0;i<N.length;i++)N[i].forEach((q,j)=>z[j]+=x[i]*q);for(let y of Y){let val=z.reduce((a,b,j)=>a+b*y[j],0n);if(min===undefined||val<min)min=val}}return Number(min*10n**15n/(h*k*g))/1e15}
;
const sy=Y,su=B,pl=add,m=mul,s=sq,pow=(x,j)=> j===0?sc(1):j===1?x:m(x,pow(x,j-1));
function divAxis(a,n,Ydir) {
 let x=a.N.map(t=>[...t]); if(Ydir) x=x[0].map((_,i)=>x.map(y=>y[i]));
 for(let i=2;i<x.length;i++) for(let j=0;j<x[i].length;j++) x[i][j]-=BigInt(n)*x[i-2][j];
 if(x.slice(-2).some(row=>row.some(t=>t))) return null;
 x=x.slice(0,-2); if(Ydir)x=x[0].map((_,i)=>x.map(y=>y[i]));return P(x,a.d)
}
function calc(la,C0,om,K=14){
 let R=add(1,s(su)),T=m(2,su),H=add(1,neg(s(su))),b=add(1,m(K,s(sy))),Z0=m(2,sy),Z1=add(1,neg(m(K,s(sy)))),P0=m(K,s(Z0)),P1=s(Z1),W=add(m(P0,Z0),m(P1,Z1));
 let D0=m(pow(R,3),pow(b,3)), X=add(m(pow(T,3),pow(b,3)),m(W,pow(H,3))), S=add(X,m(-.45,D0)), Q=add(X,m(-0.4,D0)), B0=s(D0),
 Lam=add(m(la,B0),m(1.42,S,D0),m(-4.7,s(S))),L1=add(m(1.42,D0),m(-9.4,S)), c=add(m(C0,B0),m(-0.0152,B0),s(Q)),o=add(m(om,B0),m(0.42,Lam)),g9=add(m(9,B0),m(-3,L1,D0));
 let D=add(m(3,c,s(R)),neg(m(o,s(T)))),L=add(m(add(c,o),s(R)),neg(m(2,o,s(T)))),N=m(T,add(L,m(o,s(T))));
 let f=m(T,add(m(T,pow(b,3)),neg(m(H,W)))),Y=i=>add(m(H,i,s(R),s(b)),neg(X));
 let Sx=sc(0),I=i=>add(m(H,i),neg(m(T,b))),W0=m(-0.63,L1,T,pow(R,4),pow(b,5));
 let A=add(Sx,m(Lam,add(m(T,add(m(2,s(R)),neg(m(3,s(T)))),pow(b,3)),m(W,H,add(m(3,s(T)),neg(s(R))))),pow(R,3),pow(b,3)),m(c,pow(R,6),pow(b,6)),neg(m(g9,s(H),s(f))));
 let Bi=i=>neg(add(m(T,Sx),m(Lam,add(m(2,s(T),s(R),pow(b,3)),m(2,T,H,i,s(R),s(b)),m(-3,X,T)),pow(R,3),pow(b,3)),m(add(m(N,b),m(o,s(T),H,i)),pow(R,4),pow(b,5)),m(g9,s(H),f,Y(i)),m(W0,s(H),f,I(i)))),B=Bi(Z0),E=Bi(Z1);
 let Ji=(i,j)=>neg(m(s(H),add(Sx,m(Lam,add(m(-3,X),m(2,H,add(i,j),s(R),s(b))),pow(R,3),pow(b,3)),m(add(m(L,b),m(o,T,H,add(i,j))),pow(R,4),pow(b,5)),m(g9,Y(i),Y(j)),m(W0,add(m(I(i),Y(j)),m(I(j),Y(i))))))),J=Ji(Z0,Z1);
 let Fi=(i,p)=>add(m(3,Sx,s(R),s(b)),m(Lam,add(m(2,T,s(R),pow(b,3)),m(4,H,i,s(R),s(b)),m(-3,X)),pow(R,5),pow(b,5)),m(add(m(D,b),m(4,o,T,H,i)),pow(R,6),pow(b,7)),m(p,Ji(i,i))),F=Fi(Z0,P0),G=Fi(Z1,P1);
 let Z=add(m(24,s(R)),m(25000,s(T))),BZ=m(6,pow(R,15),pow(b,9),W),RJ=m(6,H,pow(R,15),Z,pow(b,9)),Fi0=m(-15,RJ,W,s(b)),J2=m(-25000,6,6,s(H),s(T),s(W),pow(R,14),pow(b,6)),dJ=(i,j)=>add(m(RJ,add(m(2,pow(b,3)),m(div(394,15),W),m(-6,s(b),add(i,j)))),J2);
 B=add(m(Z,B),BZ);E=add(m(Z,E),BZ);
 F=add(m(s(Z),F),Fi0,m(P0,dJ(Z0,Z0)));G=add(m(s(Z),G),Fi0,m(P1,dJ(Z1,Z1)));J=add(m(s(Z),J),dJ(Z0,Z1));
 return [A,add(m(A,F),neg(m(P0,s(B)))),add(m(A,F,G),neg(m(P0,P1,A,s(J))),neg(m(P0,s(B),G)),neg(m(P1,s(E),F)),m(2,P0,P1,B,E,J))].map(x=>{
  let y; while((y=divAxis(x,1,0)))x=y;while((y=divAxis(x,K,1)))x=y;
  return x;
 })
}
function test(Lam,c,o,cut,vcuts=[0,.1285],K=45) {
 let cuts=typeof cut==='number'?[0,cut,1]:cut; 
 return calc(Lam,c,o,K).map(x=>{
 let n=x.N.length-1,k=x.N[0].length-1;
 return [n,k,...cuts.slice(1).map((r,i)=>vcuts.slice(1).map((b,j)=>bounds(x,cuts[i],r,vcuts[j],b,n,k)))];
 });
}



let vals=test(1.2,2.84,5.4,[0,.018,.24,.34,.42,.49,.58,1],[0,.07,.10,.12,.17,.19,.225],11);
for(let [a,b,...u] of vals) {
 let mn=Math.min(...u.flat());
 if(!(mn>0)) throw Error("bad");
 console.log(a,b,mn)
}
