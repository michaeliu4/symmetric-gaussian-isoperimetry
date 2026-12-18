// Directed fixed-point intervals. No floating-point arithmetic in a proof check.
const S = 10n**30n;
function F(a,b){if(b<0n){a=-a;b=-b}return a>=0n?a/b:-((-a+b-1n)/b)}
const C=(a,b)=>-F(-a,b);
function q(v){if(Array.isArray(v))return v;let a=String(v),sg=1n;if(a[0]==="-"){sg=-1n;a=a.slice(1)}let [i,j=""]=a.split(".");let n=sg*BigInt((i||"0")+j),d=10n**BigInt(j.length);return [F(n*S,d),C(n*S,d)]}
function add(u,v){u=q(u);v=q(v);return[u[0]+v[0],u[1]+v[1]]}
function neg(a){a=q(a);return[-a[1],-a[0]]}
function sub(a,b){return add(a,neg(b))}
const min=(a)=>a.reduce((x,y)=>x<y?x:y), max=a=>a.reduce((x,y)=>x>y?x:y);
function mul(u,v){u=q(u);v=q(v);const w=u.flatMap(x=>v.map(y=>x*y));return[F(min(w),S),C(max(w),S)]}
function div(u,v){u=q(u);v=q(v);if(v[0]<=0n&&v[1]>=0n)throw Error("zero denominator");const x=u.flatMap(a=>v.map(b=>[F(a*S,b),C(a*S,b)]));return[min(x.map(e=>e[0])),max(x.map(e=>e[1]))]}
function isq(n){if(n===0n)return 0n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const s=(r+n/r)/2n;if(s>=r)return r;r=s}}
function sqr(a){a=q(a);if(a[0]>=0n)return[F(a[0]**2n,S),C(a[1]**2n,S)];if(a[1]<=0n)return sqr(neg(a));return[0n,C(max(a.map(x=>x*x)),S)]}
function sqrt(a){a=q(a);if(a[0]<0n)throw Error("negative radicand");const x=isq(a[0]*S),y=isq(a[1]*S);return[x,y+(y*y<a[1]*S?1n:0n)]}
const fun=(vs,f)=>vs.reduce(f), plus=(...vs)=>fun(vs,add), times=(...vs)=>fun(vs,mul), power=(a,n)=>n===0?q(1):times(...Array(n).fill(a));
function exp(a){a=q(a);if(a[0]<-S/2n||a[1]>S/2n)throw Error("exp cutoff");let sum=q(1),term=q(1);for(let i=1;i<=25;i++){term=div(mul(term,a),i);sum=add(sum,term)}return [sum[0]-1n,sum[1]+1n]} // Tail <= 2*(1/2)^26/26! < 1e-30.
let counts=0;function gt(a,b){if(q(a)[0]<=q(b)[1])throw Error("lower sign "+show(a)+" <= "+show(b));counts++}
function lt(a,b){gt(b,a)}
function show(a){a=q(a);return a.map(x=>x.toString()).join(":")+" [scale 1e-30]"}
function say(s,a){console.log(s+" "+show(a))}
const b=".169",g=".492",b2=sqr(b),loss=sub(2,mul("1.25",b));
const pI=["3.14159265358979","3.14159265358980"].map((v,i)=>q(v)[i]),sp=sqrt(pI);
const rows=[[".610","1.26","1.285",".638",".04060",".025",".57374","1.485","1.317",".20",".117"],[".342",".54","1.285",".635",".03068",".015",".306","1.097","1.297",".197",".048"],[".300",".41","1.11",".634",".02761",".0125",".26236","1.033","1.293",".196",".040"]];
for(const [t,H,l,y,X,P,N,w,J1,J2,J3] of rows){
 const yf=div(add(2,times(b2,l,t)),times(141,sqr(".15"))),Xf=mul(b2,add(yf,mul(l,t))),Qf=sub(1,Xf),Pf=div(times(yf,add(Xf,mul(b2,H))),2);
 const Nf=div(plus(div(mul(4,t),3),mul(b,H)),loss);
 const wf=div(plus(yf,t,mul(b,sqrt(div(mul(H,Nf),Qf)))),sub(mul(2,Qf),sqrt(Qf)));
 [ [yf,y],[Xf,X],[Pf,P],[Nf,N],[wf,w] ].forEach(([a,c])=>lt(a,c));
 const j=mul(mul("1.25",b),add(1,times(2,b,wf)));
 lt(add("1.08",div(times(j,4),mul(3,loss))),J1);
 lt(add(b,div(mul(j,b),loss)),J2);lt(times("1.25",b2,power(wf,3)),J3);
 const Yf=add(Nf,mul(Qf,sqr(wf))); if(t===".342")lt(Yf,"1.48"); if(t===".300")lt(Yf,"1.299");say("row "+t+" Y",Yf);
}
const hs=[[".44",".68","1.285",".342",".54",rows[0]],[".41",".62","1.11",".300",".41",rows[1]]];
for(const [eta,w,l,t1,H1,[,,,y,,P,,,j1,j2,j3]] of hs){
 const rho2=div(l,".971"),C0=plus(div(".155",eta),div(mul(b,j1),mul(4,w))),F0=div(mul(b,j2),mul(4,w));
 const head=add(mul(eta,sub(mul(2,y),1)),div(mul(b,add(j3,mul(j2,P))),mul(4,w)));
 const g0=sub(sub(1,C0),times(l,plus(F0,mul(b,w),mul(b2,y))));
 const low=sub(mul(t1,sub(g0,div(times(rho2,sqr(F0)),mul(4,C0)))),head),hp=sub(H1,P);
 const hig=sub(sub(mul(hp,g0),mul(head,l)),div(mul(rho2,sqr(add(mul(hp,F0),head))),times(4,hp,C0)));
 gt(low,".00046");gt(hig,".0021");say("row "+t1+" T margin",low);say("row "+t1+" h margin",hig);
}
const zb=".162", nb=".736", mb=".490", eb=".16", cb=".58", hb=".54", Qb=".969", kb=".342";
lt(mul(b,add(sqrt(mul(".62",kb)),sqrt(mul("1.48",zb)))),".16059");
lt(div(add(mul("3.574",kb),mul(b,hb)),loss),".73436");
for(const r of [q(0),div(zb,sqr(cb))]) {
 const p1=mul(div(mul(b,nb),mul(mb,sqrt(zb))),sub(div(add(sqrt(zb),mul(b,mb)),cb),r));
 const p2=div(add(div(times(sub(Qb,mul(b2,hb)),r),sub(1,eb)),div(times(b2,hb,sub(1,r)),eb)),sub(Qb,zb));
 lt(add(p1,p2),r[1]===0n?".648":".964");
}
gt(div(1,add(2,div(".02761",sub(1,mul(b,".58"))))),".492");
gt(div(1,times(add(1,div(".413",36)),add(sqrt(add(1,div(b2,144))),div(b,12)))),".974");
const a=".110";
const ex1=sub(neg(mul("1.33",b)),neg(div(mul("3.323",a),mul(3,add(1,div(times(".75",a,6),"3.323"))))));
const jl1=div(exp(ex1),mul(6,sqr(add(1,times(".75",a,"1.33")))));
const jl2=div(times(div(mul(15,sp),144),exp(neg(mul("1.806",b)))),power(add(1,times(".75",b,"1.806")),4));
const e3=div(mul(2,b),sp),jl3=div(times(div(sp,8),exp(neg(e3))),add(1,e3));
gt(jl1,".12018");gt(jl2,".05965");gt(jl3,".15376");gt(sub(jl2,div(mul(3,sp),16)),"-.274");
const t=".1875", h="2.272";
const Nu=add(mul(".095",h),".420"); // after maximizing the combined r expression at r=1
lt(div(sqr(add(sqrt(t),mul(b,sqrt(div(times("2.28","1.30"),2))))),".972"),".420");
const Rup=times(".375",plus(".120",mul(b,plus(times(".222","1.11"),mul(".35",h),div(Nu,8)))));
const Rlo=mul(".92",add(times(".971",".120"),mul(".15",sub(".153",div(".137",2)))));
gt(Rlo,Rup);say("reverse gap",sub(Rlo,Rup));
function qmax(A,Lin){return add(A,div(sqr(Lin[0]),mul(4,Lin[1])))}
const jratio=qmax(plus("1.293",times(".196","1.202"),div(".040",".137")),[mul(".196","1.07"),"1.293"]);
const wratio=div(qmax(add("3.574",times("3.11",b,"1.202")),[times("3.11",b,"1.07"),"3.574"]),loss);
lt(jratio,"1.83");lt(wratio,"2.365");
const Pupper=add(".634",div(mul(".3",add(1,mul(b,sqrt(mul("1.83","1.11"))))),sub(1,mul(b2,".634"))));
lt(Pupper,"1.0132");lt(mul(Pupper,b),".172");
const Nz="3.15",NN=4, g3=power(g,3);
lt(div(sub(add(sqrt(div(Nz,".9928")),".0004"),mul(g,Nz)),mul(4,g3)),".49");
const w0="1.7", c1=add(mul(2,w0),mul(3,g)), c2=add(1,div(mul(2,g),w0)), de=sqr(mul(w0,g));
lt(add(div(1,sqr(g)),div(mul(c1,g),de)),"7.561"); gt(div(add(c1,mul(c2,g)),de),"8.08");lt(div(c2,de),"2.257");
const vp=add(div("2.365",g),div(sqr(add(mul(sqrt(div("1.11",2)),2),div(mul(b,add(sqrt("1.83"),mul(".172",sqrt("1.11")))),sqrt(2)))),"1.985"));
lt(vp,"6.23");
const tcoef=div(sub(1,times(2,b2,".634","1.11")),sub(1,mul(b2,".634")));gt(tcoef,".977");
const plateau=sqrt(times("1.83",sqr("1.019"),"1.11"));lt(plateau,"1.46");
const phi0=add(sqrt(mul("1.83",add(times(sqr(mul("1.019",Nz)),"1.11"),div(mul("2.365",".49"),mul(2,sub(1,sqr(".52"))))))),mul(".172",sqrt(div(times("2.365",".49","1.11"),2))));
lt(phi0,"4.87");
for(const z of ["0",".85"]){
 const N=add(Nz,z),coef=sub(sub(sub(mul(".977",N),div(".62",".352")),div(mul("6.23",N),140)),mul(add(".15",mul(".024",z)),add("4.87",mul("1.46",z))));
 gt(coef,add(".38",mul(".55",z)));
}
const A=sqrt(mul("1.83","1.11")),BB=mul(".634","1.11"),v0=sub(sub(1,mul(A,".15")),times(BB,sqr(".15")));
gt(div(sqr(v0),".62"),".957"); lt(div(times(2,v0,add(div(A,42),div(BB,140))),".62"),".10");
const Pyt=sub(1,mul(".088","8.08"));
const sE=plus(".00205",times(".009545625",".85"),times(".0807984",sqr(".85")),neg(times(".008649",power(".85",3))));gt(sE,0);
const ypoly= [".60","-.093"], Tpoly=[".15",".034875"], npoly=["3.15","1"], tp=[".38",".55"];
function polyadd(U,V){return Array.from({length:Math.max(U.length,V.length)},(_,i)=>add(U[i]??0,V[i]??0))}
function polymul(U,V){const p=Array(U.length+V.length-1).fill(q(0));U.forEach((u,i)=>V.forEach((v,j)=>p[i+j]=add(p[i+j],mul(u,v))));return p}
const inside=polyadd(polyadd(polymul(npoly,ypoly),[mul(neg(Pyt),".0004")]),polymul(tp,Tpoly));
const right=polyadd(polymul(inside,ypoly),[neg(Pyt)]);
const htwo=polyadd(polyadd(npoly.map(a=>mul("7.561",a)),[mul("2.257","1.023")]),polymul(npoly,npoly).map(x=>neg(div(x,"1.023"))));
const final=polyadd(right,polymul(ypoly,htwo).map(a=>neg(mul(".088",a))));
[".0118",".1209","-.0187","-.0012"].forEach((v,i)=>gt(final[i],v));
final.forEach((v,i)=>say("closing coefficient "+i,v));
console.log("Directed scalar checks passed: "+counts);