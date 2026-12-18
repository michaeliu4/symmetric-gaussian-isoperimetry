const packed={"h78":[[0.415,2.6,0.895753],[0.427,2.55,0.895753],[0.437,2.5,0.895753],[0.448,2.4,0.895753],[0.47,2.22,0.895753],[0.48,2.14,0.895753],[0.49,2.06,0.895753],[0.502,1.96,0.895753]],"h78z":[[123335498,179734085,30081695,681177459,-1830172527,1515459763,3724476482,-10000000000,8910296213,-2874303397,0,0,0,0,0],[119421231,160427421,47803751,464068989,-1116190431,220319773,4781978659,-10000000000,8345955300,-2610382636,0,0,0,0,0],[114902331,145418787,46422196,348194928,-696668415,-587284540,5461701200,-10000000000,7974776067,-2436207425,0,0,0,0,0],[104303132,123012940,13008405,315053485,-410611853,-1403504471,6310632283,-10000000000,7390214229,-2142334855,0,0,0,0,0],[87252489,81438223,51371204,-130526271,1027488725,-3928976780,8320890055,-10000000000,6390999271,-1694447395,0,0,0,0,0],[80089719,68680102,43241987,-163269575,1166563787,-4226037818,8595881810,-10000000000,6215972300,-1606868395,0,0,0,0,0],[73273528,56225962,50046072,-258472017,1472228256,-4756915957,9019650590,-10000000000,6001873992,-1510193970,0,0,0,0,0],[65143005,43547500,53169341,-337753511,1741340765,-5231009231,9397839696,-10000000000,5811962639,-1424144906,0,0,0,0,0]]}; const load=k=>packed[k];

const I=n=>BigInt(n),z=[0n],one=[1n],gcd=(a,b)=>{while(b!==0n){let t=a%b;a=b;b=t}return a<0n?-a:a},lcm=(a,b)=>a/gcd(a,b)*b;
const norm=(p,d)=>{let q=d;for(let a of p){q=gcd(a,q);if(q===1n)break}return {p:q>1n?p.map(x=>x/q):p,d:d/q}};
function num(a,d=1n){if(typeof a=="number"&&!Number.isInteger(a))return norm([I(Math.round(a*1e12))],I(d)*10n**12n);return typeof a==="object"?a:norm([I(a)],I(d))}
const sc=(c,A)=>mul(num(c),A);
function plus(...aa){let ar=aa.map(x=>num(x)),d=ar.reduce((w,x)=>lcm(w,x.d),1n),p=Array(Math.max(...ar.map(x=>x.p.length))).fill(0n);for(let x of ar){let k=d/x.d;for(let i=0;i<x.p.length;i++)p[i]+=x.p[i]*k}return norm(p,d)}
function mul(...aa){let p=[1n],d=1n;for(let x of aa){let a=num(x),q=Array(p.length+a.p.length-1).fill(0n);for(let i=0;i<a.p.length;i++)for(let j=0;j<p.length;j++)q[i+j]+=p[j]*a.p[i];p=q;d*=a.d}return norm(p,d)}
function pw(a,n){return mul(...Array(n).fill(a))}
function der(a){return norm(a.p.slice(1).map((x,j)=>x*I(j+1)),a.d)}
function int(a){let d=1n;for(let i=1;i<=a.p.length;i++)d=lcm(d,I(i));return norm([0n,...a.p.map((v,i)=>v*(d/I(i+1)))],a.d*d)}
let ch=Array(75).fill(0).map((x,i)=>{let p=[1n];for(let j=1;j<=i;j++)p.push(p.at(-1)*I(i-j+1)/I(j));return p}),cache={};
function bm(a,b,d){let key=[a,b,d].join(",");if(cache[key])return cache[key];let A=I(Math.round(1000*a)),B=I(Math.round(1000*b)),L=ch[d].reduce(lcm,1n),p=ch[d].map((x,i)=>ch[d].map((w,j)=>{let y=0n;for(let k=Math.max(0,j-d+i);k<=Math.min(i,j);k++)y+=ch[i][k]*ch[d-i][j-k]*A**I(j-k)*B**I(k);return y*1000n**I(d-j)*(L/w)}));return cache[key]={p,d:L*1000n**I(d)}}
function bern(a,l,r,d=64){let B=bm(l,r,d);if(a.p.length>d+1)throw "degree"+a.p.length;return {p:B.p.map(x=>a.p.reduce((y,z,j)=>y+z*x[j],0n)),d:B.d*a.d}}
function ratios(B){let d=B.reduce((v,q)=>lcm(v,q.d),1n);return B.map(x=>x.p.map(y=>y*(d/x.d)))}
function TF(y,n){let u=I(y),D=I(n),q=1n,p=1n,A=n%2?79788456080286535587989211986876373695171726233n:1n,B=(n%2?10n**47n:1n)*I([48,105][n-8]),t=0n,g=0n,R=1n;
for(let j=0n;j<=500n;j++){R=lcm(R,D+2n*j)}
for(let j=0n;j<=500n;j++){if(j>0n){p*=-u*u;q*=2n*j;g*=2n*j;t*=2n*j}g+=p;t+=p*(R/(D+2n*j))}let H=q*B*R;
return [A*g*R,H-A*t*u**D].map(x=>num((2n*x*10n**38n+H)/(2n*H),10n**38n))}
function test90(i){
let [n,b0,b1,h,top]=load('r78')[i],d=n-1,co=load('z78')[i].map(x=>num(x,10n**10n)),Y=co.slice(0,13),v=co.slice(13,20),η=co.slice(20,33),k=co[33],w=co[34],λ=load('d78')[i],δ=sc(.25,pw(plus(b1,-b0),2)),mn=[1e9,1e9,1e9,1e9,1e9],cells=0;
for(let y of Array.from({length:15},(_,i)=>i+2)){if(y-.5>=top||y+.5<=h)continue;
let r=norm([I(2*y),2n],2n),t=pw(r,2),D=mul(num(1,4),plus(r,4)),J=pw(D,13),Tj=mul(t,J),M=plus(r,-4),N=(V,a)=>plus(...V.map((x,j)=>mul(x,pw(M,j),pw(D,a-j)))),dy=(z,a)=>plus(mul(D,der(z)),mul(num(-a,4),z)),Ny=N(Y,12),Nv=N(v,6),Ne=N(η,12),Je=mul(D,Ne),Jv=mul(pw(D,7),Nv),Jve=mul(pw(D,6),dy(Nv,6)),Jvee=mul(pw(D,5),dy(dy(Nv,6),7)),Ae=plus(mul(plus(t,-n),Je),mul(r,dy(Ne,12))),Ee=mul(t,plus(Je,mul(-1,r,dy(Ne,12)))),[g0,T0]=TF(y,n);
let coeff=[g0,mul(-y,g0)];for(let j=2;j<=31;j++)coeff.push(mul(num(-1,j),plus(sc(y,coeff.at(-1)),coeff.at(-2))));
let gg=coeff.reduce((d,f)=>lcm(d,f.d),1n),G=norm(coeff.map(x=>x.p[0]*(gg/x.d)),gg),T=plus(T0,1e-12,sc(-1,int(mul(pw(r,n-1),G))));
let pl=Math.max(h,y-.5)-y,pr=Math.min(top,y+.5)-y,pm=(pl+pr)/2,pieces=y<=6?[[pl,pm],[pm,pr]]:[[pl,pr]];
for(let [l,V]of pieces){let [e,f,q]=ratios([Je,Jv,J].map(x=>bern(x,l,V)));for(let j=0;j<=64;j++){if(100000000n*e[j]<=998n*q[j]||100000000n*f[j]<=998n*q[j])throw 'support sign';mn[3]=Math.min(mn[3],Number(e[j]*10n**14n/q[j])/1e14);mn[4]=Math.min(mn[4],Number(f[j]*10n**14n/q[j])/1e14)}}
for(let b of [b0,b1]){let jy=plus(mul(D,Ny),mul(-1,k,plus(b,-b0),J)),Ay=plus(mul(plus(t,-n),jy),mul(r,dy(Ny,12))),Ey=mul(t,plus(jy,mul(-1,r,dy(Ny,12)))),p=plus(b,sc(-1,λ)),Z=plus(.5208801,mul(p,plus(T,-.37)));for(let sg of [-1,1]){let Lr=mul(pw(r,n-1),plus(G,num(sg,10n**29n))),L=mul(r,Lr);for(let pol of [0,1]){let K=num(pol,2*d),ℓ=pol?num(1,d):num(1,d-1);
let c0=plus(mul(Tj,plus(L,-1e-6)),Ey,sc(3,Ee),mul(-1,K,b,t,t,Je),mul(L,t,plus(sc(b,Jv),mul(w,J,plus(t,-d))))),
c1=plus(mul(-1,Tj,Z),mul(-b,t,plus(jy,sc(3,Je))),sc(-1,Ee),mul(K,t,t,Je),mul(L,plus(mul(t,Jv,plus(mul(ℓ,plus(pw(b,2),sc(-1,δ))),-1)),mul(plus(d-1,sc(-1,t)),r,Jve),mul(t,Jvee),mul(w,Tj,d,b,.5))),mul(-1,δ,k,Tj)),
c2=plus(Ay,sc(3,Ae),mul(b,t,Je,plus(1,K)),mul(L,plus(mul(b,r,Jve),mul(-2,b,ℓ,t,Jv),mul(-1,w,Tj)))),
c3=plus(sc(-1,Ae),mul(-1,K,t,Je),mul(L,plus(mul(ℓ,t,Jv),sc(-1,Jvee))),mul(Lr,Jve)),
val=x=>plus(c0,mul(c1,x),mul(c2,x,x),mul(c3,x,x,x)),dv=x=>plus(c1,mul(2,c2,x),mul(3,c3,x,x)),A=val(h),E=val(r),B=plus(sc(3,A),mul(dv(h),plus(r,-h))),C=plus(sc(3,E),mul(dv(r),plus(h,sc(-1,r))));
for(let [lo,hi]of pieces){let m=ratios([A,B,C,E,Tj].map(x=>bern(x,lo,hi)));cells++;for(let j=0;j<=64;j++){let [a,b,c,e,q]=m.map(t=>t[j]);if(a<=0n||e<=0n)throw 'angular endpoint';mn[0]=Math.min(mn[0],Number(a*10n**16n/q)/1e16);mn[1]=Math.min(mn[1],Number(e*10n**16n/q)/1e16);if(b<0n||c<0n){let dd=4n*a*c**3n+4n*b**3n*e+27n*a*a*e*e-b*b*c*c-18n*a*b*c*e;if(dd<=0n)throw 'angular discriminant';mn[2]=Math.min(mn[2],Number(dd*10n**21n/q**4n)/1e21)}}}
}}}}return [i,mn,cells]}
function chk77(row,lower){
let [b0,R,ppos]=load('h78')[row],Rs=I(Math.round(R*1e3)),u=num(1000000n,Rs*Rs),j=num(1000n,Rs),V=load('h78z')[row].map(x=>num(x,10n**8n)),A=V.slice(0,10),H=V.slice(10,15);H.push(sc(-1,plus(...H)));
let mn=[1e9,1e9,1e9,1e9],z0=0;
for(let ix=0;ix<4;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.25,(ix+1)*.25,14);mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,b0,ppos,0]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.5:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j)}
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<8;X++){let M=bm(X*.125,(X+1)*.125,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.60],[.60,.80],[.80,.93],[.93,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn.slice(0,3)}

for(let i=0;i<packed.h78.length;i++)console.log(JSON.stringify([chk77(i,false),chk77(i,true)]));
