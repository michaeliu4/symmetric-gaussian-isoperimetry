// Run with Node.js; exact rational arithmetic, decimal print only.
const QC=(()=>{
 const I=n=>[BigInt(n),1n];function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n;}
 function F(s,t){if(Array.isArray(s))return s;if(t!==undefined){s=BigInt(s);t=BigInt(t);const d=gcd(s,t);return [s/d,t/d];}s=String(s);let [a,b='']=s.split('.');return F(BigInt(a+b),10n**BigInt(b.length));}
 const zero=I(0),one=I(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),inv=a=>a[0]<0n?[-a[1],-a[0]]:[a[1],a[0]],neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],val=a=>Number(a[0]*100000000000000000000n/a[1])/1e20;
 const P=(...vs)=>vs.map(x=>Array.isArray(x)?x:F(x)),sc=(p,a)=>p.map(x=>mul(x,Array.isArray(a)?a:F(a))),ps=(...pols)=>pols.reduce((p,q)=>Array.from({length:Math.max(p.length,q.length)},(_,i)=>add(p[i]??zero,q[i]??zero)),[zero]),pm=(...pols)=>pols.reduce((p,q)=>{let a=Array(p.length+q.length-1).fill(zero);for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)a[i+j]=add(a[i+j],mul(p[i],q[j]));return a;},[one]),sq=p=>pm(p,p),qt=(p,q)=>p.reduceRight((a,b)=>ps(pm(a,q),[b]),[zero]),mi=p=>p.reduce((a,b)=>lt(a,b)?a:b);
 const x=P(0,1),y=sq(x),pp=(a,n)=>pm(...Array(n).fill(a));const der=p=>p.slice(1).map((q,j)=>mul(q,F(j+1)));
 const ci=Array.from({length:120},(_,n)=>{let c=1n;return Array.from({length:n+1},(_,k)=>{if(k)c=c*BigInt(n+1-k)/BigInt(k);return c;});});
 function bern(p,n,l,r){if(p.slice(n+1).some(q=>q[0]))throw Error("degree");p=p.slice(0,n+1);l=F(l);r=F(r);const lc=(a,b)=>a/gcd(a,b)*b,B=lc(l[1],r[1]),A=l[0]*(B/l[1]),C=r[0]*(B/r[1]);const D=p.reduce((v,u)=>lc(v,u[1]),1n),d=p.map(([u,v])=>u*(D/v));const powers=a=>{let r=[1n];for(let j=1;j<=n;j++)r.push(r[j-1]*a);return r;},ap=powers(A),cp=powers(C),bp=powers(B);const ans=Array(n+1).fill(0n);for(let j=0;j<d.length;j++){if(d[j]===0n)continue;let f=d[j]*bp[n-j];for(let v=0;v<=j;v++){const t=f*ci[j][v]*ap[j-v]*cp[v];if(t===0n)continue;for(let k=0;k<=n-j;k++)ans[k+v]+=t*ci[n-j][k];}}let b=0;for(let i=1;i<=n;i++)if(ans[i]*ci[n][b]<ans[b]*ci[n][i])b=i;return val([ans[b],D*bp[n]*ci[n][b]]);}
 const pmin=(p,l)=>val(mi(qt(p,P(l,1)).slice(0,p.length)));
 const s0=(a,j)=>{let n=1n;for(let i=1;i<=j;i++)n*=BigInt(a+(i-1)*2);return n;};
 const round=(v,base=10n**16n)=>{const [u,d]=v,k=u*base,sg=k<0n?-1n:1n;return F((k+sg*(d/2n))/d,base);};
 return {F,add,mul,inv,neg,sub,lt,val,P,sc,ps,pm,sq,qt,mi,x,y,pp,der,bern,pmin,s0,round};
})();
const run=(rows)=>{
const {F,add,mul,inv,sub,lt,val,P,sc,ps,pm,sq,qt,mi,x,y,bern,pmin}=QC;
const u=(k,l)=>mul(F(k),inv(F(l))),s=(a,b)=>sub(F(a),F(b)),a=(...v)=>v.map(z=>F(z)).reduce(add,F(0)),m=(...v)=>v.map(z=>F(z)).reduce(mul,F(1)),n=(z)=>mul(F(-1),F(z)),pos=z=>lt(F(0),z);
return rows.map(row=>{const [k,p0,p1,L,y0,B,U0,U1,C0,V0,eta,lam,a1,a2,a3,z0]=row,d=k-1;
 const quart=ps(sq(P(2,1,-k*d)),sc(pm(sq(P(3,-2*d)),P(0,u(4,m(p0,p0)),s(1,u(4,m(p0,p0))))),-1));
 const qp=qt(quart,P(y0,-1)); while(qp.at(-1)[0]===0n)qp.pop(); const qmin=pmin(qp,0);
 const f=t=>u(m(t,t),a(1,m(2,t)));
 const BB=u(2,s(s(1,m(d,f(y0))),f(s(1,m(d,y0)))));
 const fp=ps(pm(P(2*d,0,1),ps(P(V0),sc(sq(P(n(C0),1)),-1))),P(0,m(d,p1),-d),pm(y,sq(P(n(p1),1))));
 const vv=bern(fp,4,U0,U1);
 const defect=s(u(d,2),m(U0,s(U0,p1))),loss=pos(defect)?val(m(defect,defect)):0;
 const H=P(1,0,a3),H2=sq(H),Q=ps(sc(H,a1),P(a2)),Q1=ps(sc(H2,a1),sc(P(1,0,n(a3)),a2));
 const l=s(L,eta),k0=s(C0,eta), e0=s(L,p0);
 const verify=lt(BB,F(B))&&!lt(u(m(k+2,p0),B),F(U0))&&!lt(m(U1,s(U1,p1)),F(d))&&lt(F(eta),inv(e0))&&lt(inv(a(1,m(e0,e0))),u(k0,l));
 if(!verify)throw Error("aperture:"+JSON.stringify(row)+JSON.stringify([val(BB),val(u(m(k+2,p0),B)),val(m(U1,s(U1,p1))),val(inv(e0)),val(inv(a(1,m(e0,e0)))),val(u(k0,l))]));
 const vv2=[p0,p1].map(p=>{const R0=u(p,B),A=ps(sc(H2,m(2,R0)),Q1),B0=pm(x,ps(H2,sc(pm(Q,H),p))),C=ps(sc(H2,s(R0,m(lam,V0))),sc(Q1,-1),pm(y,Q,H));
 const hinge=ps(sc(B0,l),sc(A,m(-2,k0))), cs=ps(sc(pm(ps(A,sc(H2,m(lam,l,l))),ps(C,sc(H2,m(lam,k0,k0)))),4),sc(sq(ps(B0,sc(H2,m(2,lam,l,k0)))),-1));
 const bef=ps(sc(pm(A,C),4),sc(sq(B0),-1));
 return [bern(bef,10,"0",z0),pmin(hinge,z0),bern(cs,10,z0,"1.6"),pmin(cs,"1.6")];});
 if(!(qmin>0&&vv>loss&&vv2.flat().every(z=>z>0)))throw Error(JSON.stringify({row,qmin,vv,loss,vv2}));
 return [qmin,vv,loss,...vv2.map(z=>z.map(t=>t))];});
};
const rows=[[5,".62",".646","7.8",".065","2.617","1.658","2.349","1.7342",".3959",".139",".0869",".1005",".0841",".8019",".32"],[6,".61",".632","8.5",".068","2.526","1.931","2.575","1.8988",".4744",".126",".0725",".102",".0862",".8413",".32"],[7,".59",".62","9.1",".068","2.454","2.163","2.78","2.0397",".566",".117",".062",".1103",".0877","1.1213",".32"],[7,".60",".62","8.8",".073","2.429","2.223","2.78","2.0411",".5642",".121",".0621",".1068",".0888",".7992",".32"],[5,".595",".62","8.4",".057","2.653","1.569","2.334","1.7004",".4215",".128",".0858",".0901",".0776",".8198",".26"],[5,".588",".62","8.6",".055","2.662","1.546","2.334","1.6955",".435",".124",".0822",".087",".0754",".7583",".26"]];
console.log(JSON.stringify(run(rows)));
