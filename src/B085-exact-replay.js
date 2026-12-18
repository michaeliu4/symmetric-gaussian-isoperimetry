// Exact rational scalar comparisons for B085.
const checks = (() => {
const abs=a=>a<0n?-a:a;
const gc=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
const r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const g=gc(a,b);return[a/g,b/g]};
const a=(x,y)=>r(x[0]*y[1]+x[1]*y[0],x[1]*y[1]);
const m=(x,y)=>r(x[0]*y[0],x[1]*y[1]);
const d=(x,y)=>r(x[0]*y[1],x[1]*y[0]);
const neg=x=>[-x[0],x[1]];
const sub=(x,y)=>a(x,neg(y));
const sq=x=>m(x,x);
const pow=(x,n)=>{let v=r(1);for(let i=0;i<n;i++)v=m(v,x);return v};
const cmp=(x,y)=>x[0]*y[1]-x[1]*y[0];
const n=x=>Number(x[0]*10n**12n/x[1])/1e12;
const A=(...xs)=>xs.reduce(a,r(0));
const M=(...xs)=>xs.reduce(m,r(1));
const fac=j=>{let p=1n;for(let k=1;k<=j;k++)p*=BigInt(k);return p};
const sumExp=(x,k)=>A(...Array.from({length:k+1},(_,i)=>d(pow(x,i),r(fac(i)))));
const integral=(x,k)=>M(x,A(...Array.from({length:k+1},(_,i)=>d(pow(m(r(-1,2),sq(x)),i),r(fac(i)*BigInt(2*i+1))))));
const Tlo=r(7978845608028n,10n**13n), Thi=r(7978845608030n,10n**13n);
const PIlo=r(314159265358979n,10n**14n), PIhi=r(314159265358980n,10n**14n);
if(cmp(sq(Tlo),d(r(2),PIhi))>=0 || cmp(sq(Thi),d(r(2),PIlo))<=0)throw Error("sqrt2/pi");
const Ulo=x=>sub(r(1),m(Thi,integral(x,26)));
const Uhi=x=>sub(r(1),m(Tlo,integral(x,25)));
const Jhi=x=>m(Thi,sumExp(m(r(-1,2),sq(x)),26));
const G=u=>a(r(2,100),M(r(22,10),u,sub(r(1),u)));
const x93=r(93,100),x199=r(199,100),x201=r(201,100);
const gLo=x=>A(x,r(-22,10),m(r(44,10),Ulo(x)));
const gHi=x=>A(x,r(-22,10),m(r(44,10),Uhi(x)));
const upAt=r(43,100), rate=a(d(r(2,100),upAt),m(r(22,10),sub(r(1),upAt)));
const y=d(sub(r(1),upAt),a(r(1),upAt));
const logneg=neg(M(r(2),A(...Array.from({length:12},(_,i)=>d(pow(y,2*i+1),r(2*i+1))),d(pow(y,25),m(r(25),sub(r(1),sq(y)))))));
const d2=a(sq(rate),m(r(2),logneg));
const R9=r(2886751345949n,10n**12n);
if(cmp(sq(R9),r(25,3))<=0)throw Error("sqrt(25/3)");
const med=M(d(Thi,r(105)),pow(R9,9),A(...Array.from({length:49},(_,i)=>d(pow(r(-25,6),i),r(fac(i)*BigInt(9+2*i))))));
const mode=M(r(4096,105),r(141421356237310n,10n**14n),sumExp(r(-4),48));
const cUpper=r(56418958354777n,10n**14n);
if(cmp(M(sq(cUpper),PIlo),r(1))<=0)throw Error("c upper");
const peak=M(cUpper,a(sumExp(r(7,800),12),d(pow(r(7,800),13),m(r(fac(13)),sub(r(1),r(7,11200))))));
const vals=[
 ["u(.93) lower",sub(Ulo(x93),r(35,100))],
 ["strip at u=.35 gap",sub(G(r(35,100)),Jhi(x93))],
 ["G(1.99) negative",neg(gHi(x199))],
 ["G(2.01) positive",gLo(x201)],
 ["strip local minimum gap",sub(G(Ulo(x201)),Jhi(x199))],
 ["disk derivative bound",sub(m(r(44,10),rate),d(r(2),r(35,100)))],
 ["disk .43 squared margin",d2],
 ["rank9 median lower-radius mass gap",sub(r(1,2),med)],
 ["rank9 mode Stirling check",sub(sumExp(r(1,96),12),mode)],
 ["rank9 half perimeter gap to .56915",sub(r(56915,100000),peak)],
 ["rank9 quadratic at .07",A(r(85,100000),M(r(115,1000),r(7,100)),neg(M(r(17,10),sq(r(7,100)))))]]; 
return vals.map(([name,v])=>({name,margin:n(v),positive:v[0]>0n}));
})();
if (!checks.every(c=>c.positive)) throw Error("B085 failed");
console.log(JSON.stringify(checks,null,2));
