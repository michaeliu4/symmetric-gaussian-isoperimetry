## S79 exact arithmetic supplement

```js
// S79 exact rational binomial sign check using BigInt. See S76 supplement for conventions.
// [positive at bmax, negative at b=.50, negative at bmax], [positive at b=.50, same two negatives]
// then [row, [A,E,-Delta where needed,eta,v], number of endpoint-cells].
const packed={"r78":[[8,0.56,0.58,2.12,10.5],[8,0.58,0.611,1.9,9.9],[8,0.611,0.637,1.7,8.5],[8,0.637,0.667,1.65,7.5],[9,0.552,0.58,2.12,11],[9,0.58,0.633,1.7,10.4]],"d78":[0.325,0.1,0,0.025,0.22,0.125],"z78":[[2419453803,493346903,-2742624375,1980139417,1511936161,-1881284148,-697280461,1522224459,-72257687,-732797690,186494041,152577367,-57517011,1124177,-18616724,49534168,347054304,466160361,272527679,128797861,464643434,134481312,-622142259,474948685,124293114,-792660884,147731295,208466655,23402150,82049293,-57822491,-49324404,24150342,940931280,0],[1865550757,608858085,-2353427201,1814810111,-665963970,864957872,1270774988,-2959908409,150094907,1591845351,-420948869,-258975901,92638813,60463717,38644439,-333720858,-138118422,528457459,96739657,-158944892,350212405,207781747,-810351542,634164216,1045541497,-2380480660,-468490267,2632834094,-290382920,-1205211302,314320842,186388311,-63820993,1472874603,35053471],[1649212881,489392298,-2987723924,3882884831,-885561291,-3213309420,3239399405,532135918,-2203980061,223490162,688494879,-64112780,-92244306,132668545,483575012,230356742,-435126011,20066025,64024077,-54957371,241258420,353412849,-668612661,-493613601,1290777617,-178011323,-1583438965,654594345,1058767551,-374312480,-360577272,62084960,52471340,1262856590,63029405],[1665224787,508644490,-2969956386,3727405702,-1423986544,-2544865442,4355528638,-810369287,-3678336528,1274682562,1631319626,-351580160,-323651019,105558257,374486677,30253155,-663470155,6787239,192066338,19162032,207939001,254078806,-722651971,-276703320,1442831933,-944615707,-2084382764,2027729921,1993854142,-1374822446,-1062538314,316155187,232883350,1234015156,65479014],[2140831226,1166710706,-3441846941,1787105442,1270418670,-841107769,429307759,-759940556,-136849029,517362064,-120947148,-39612877,11194347,21103272,5868902,-173265222,-37922908,389072491,57636634,-123190912,390354901,288478998,-883197170,506746081,1292513458,-2140105454,-964793626,2234476726,132784979,-971415020,176705471,112737506,-30780157,974514278,18601618],[1928309062,1104160026,-3825488977,3533055403,423460822,-3683552989,2376357886,1041637681,-1588453163,120273524,323254258,-70445831,-8712804,66090063,229725041,-42888515,-478990071,157273842,140501898,-42688749,302078069,459851454,-826408233,-592050114,1859990758,24156205,-2099541484,510322751,1041226994,-383991540,-175266191,79890312,-1835779,1440992752,45342978]],"h78":[[0.58,2.12],[0.611,1.9],[0.637,1.7]],"h78z":[[74155790,63344354,51846604,-257481061,1517278792,-4863972121,9068660959,-9900000000,5874862229,-1468358355,0,0,0,0,0],[57801110,33146202,74185095,-440159363,1897635107,-5067840612,8443045820,-8569901846,4839213834,-1165184924,0,0,0,0,0],[44262886,17854313,68183429,-474947341,2049401312,-5382267982,8724212192,-8546012998,4636335888,-1070319500,0,0,0,0,0]]}; const load=k=>packed[k];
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
let [b0,R]=load('h78')[row],Rs=I(Math.round(R*1e3)),u=num(1000000n,Rs*Rs),j=num(1000n,Rs),V=load('h78z')[row].map(x=>num(x,10n**8n)),A=V.slice(0,10),H=V.slice(10,15);H.push(sc(-1,plus(...H)));
let mn=[1e9,1e9,1e9,1e9],z0=0;
for(let ix=0;ix<4;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.25,(ix+1)*.25,14);mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,lower?.5:b0,.826794,0],[-1,.50,.785,110],[-1,b0,.785,110]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.27:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j)}
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<4;X++){let M=bm(X*.25,(X+1)*.25,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.7],[.7,.92],[.92,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn.slice(0,3)}
for(let i=0;i<packed.h78.length;i++)console.log(JSON.stringify([chk77(i,false),chk77(i,true)]));
for(let i=0;i<packed.r78.length;i++)console.log(JSON.stringify(test90(i)));
```

Replay output:

```text
[[0.01712567515827,1,1],[0.1233711658913,1,1]]
[[0.00504454072981,1,1],[0.15151219025,1,1]]
[[0.0081868204494,1,1],[0.18548627046486,1,1]]
[0,[0.0039441243731324,0.0040837163355457,3.26109455324255e-7,0.00001000008258,0.0000099999411],112]
[1,[0.0006161109338391,0.0006161109338391,6.006267645555e-9,0.00000999028799,0.00000999990286],112]
[2,[0.0010734310029683,0.0011426842720587,5.3637799038691e-8,0.00000999999604,0.00000999995395],96]
[3,[0.0038128289134854,0.0040508882021031,4.77402087142787e-7,0.00000999998966,0.00000999978542],88]
[4,[0.0032969471894808,0.003480789021694,2.27294873894568e-7,0.00000999297468,0.00000999801362],120]
[5,[0.0012475726388296,0.0013399426731391,1.42620905556162e-7,0.00000998629753,0.00000999995208],112]
```
