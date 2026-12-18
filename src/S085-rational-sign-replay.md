## S78 exact arithmetic supplement

```js
// S78 exact rational binomial sign check using BigInt. See S76 supplement for conventions.
// [positive at bmax, negative at b=.50, negative at bmax], [positive at b=.50, same two negatives]
// then [row, [A,E,-Delta where needed,eta,v], number of endpoint-cells].
const packed={"r78":[[8,0.585,0.6,2.15,9.9],[8,0.6,0.62,2.02,9.9],[8,0.62,0.645,1.8,8.5],[8,0.645,0.667,1.64,7.5],[9,0.577,0.6,2.15,11],[9,0.6,0.633,1.9,10.4]],"d78":[0.3,0.1,0,0,0.3,0.05],"z78":[[2322082790,517748925,-2817707017,2046242007,1707593346,-2199191373,-873406565,1991829172,-75903209,-1080810733,278303512,253007568,-98809500,844589,-13083121,34991371,217793977,226773294,85988881,70825066,449539890,128010308,-597901212,437381009,4966123,-683071106,297567145,-24245428,-8382283,300550158,-107520517,-124509420,54390043,956638719,7749361],[1830472729,667188618,-2358439850,1483498701,-425403396,1581795156,902183193,-3809623553,535387998,2006601456,-613840112,-326269145,125283131,50787644,-1017517,-337019454,-23585458,626439525,83690565,-206208604,357230316,171827597,-777812665,869507356,816972008,-3013448202,-70487298,3369073729,-655995400,-1573108249,491825417,244927862,-92711772,1256526576,36578177],[1627842905,468131087,-2880450343,3811997822,-849377499,-2895122756,2948218823,-23420011,-1769970717,544549341,456416280,-123815078,-51264459,129931485,427260311,98118055,-461435843,105312779,108839230,-78221795,255764370,386923588,-659935566,-628572138,964061302,-97541220,-835875312,762954037,343804614,-489893713,-43222206,87717438,696355,1288077928,61908587],[1615804079,573796951,-3279071424,4033694368,-809372353,-3504227908,3702234759,329695924,-3194574131,650083737,1395246247,-220294583,-270712537,104733382,445664775,259172899,-558675452,-95175063,80446236,-9023005,181949461,272583735,-602025570,-456599699,1205121845,-421155526,-1777907339,1384217093,1717661780,-1021539567,-919263483,244878299,202658352,1197810775,79806652],[2306928614,1145836031,-3630293758,1647639892,2486088963,-1441985131,-1410502989,871967473,616799685,-569014488,-63756165,177609649,-44993217,7154458,-12219218,-73176219,72106450,225482424,-29959784,-53347819,425031565,263244327,-775099688,481931226,629512354,-1532340968,-47662770,1101427531,-198224338,-271047888,93827979,-9797751,3235765,826001523,15746918],[1741246083,1205404225,-4076113770,3671769151,908570063,-4283733830,2393317104,1297138875,-1729235531,155210913,341874043,-94305776,-2451147,86241906,353438188,208903017,-285764937,216824424,115003350,-125979866,264638464,461928256,-706499463,-690396016,1722028227,161969020,-2108375420,548184311,1093347903,-503689931,-158908589,114167853,-12924922,1327109098,56733335]],"h78":[[0.6,2.15],[0.62,2.02],[0.633,1.9],[0.645,1.8],[0.667,1.64]],"h78z":[[74866875,67672190,59935203,-300679956,1668929103,-5115265668,9245346005,-9900000000,5818284735,-1450866126,0,0,0,0,0],[65395773,45965513,83211200,-470820531,2106711353,-5745237914,9683107248,-9900000000,5622437643,-1361797679,0,0,0,0,0],[56574943,31801062,90395019,-553071172,2345754775,-6115013078,9900000000,-9750841085,5350711734,-1255810442,0,0,0,0,0],[49728761,23938539,81318930,-543860639,2346520845,-6143178117,9900000000,-9637010260,5199750384,-1195713435,0,0,0,0,0],[39790867,13522802,78482374,-562974239,2406372833,-6224505112,9900000000,-9489760018,5031496606,-1134764806,0,0,0,0,0]]}; const load=k=>packed[k];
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
for(let b of [b0,b1]){let jy=plus(mul(D,Ny),mul(-1,k,plus(b,-b0),J)),Ay=plus(mul(plus(t,-n),jy),mul(r,dy(Ny,12))),Ey=mul(t,plus(jy,mul(-1,r,dy(Ny,12)))),p=plus(b,sc(-1,λ)),Z=plus(.5156191,mul(p,plus(T,-.362)));for(let sg of [-1,1]){let Lr=mul(pw(r,n-1),plus(G,num(sg,10n**29n))),L=mul(r,Lr);for(let pol of [0,1]){let K=num(pol,2*d),ℓ=pol?num(1,d):num(1,d-1);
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
for(let [idx,[sign,b,p,q]]of [[1,lower?.5:b0,.808181,0],[-1,.50,.785,110],[-1,b0,.785,110]].entries()){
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
[[0.03134133309426,1,1],[0.16095911222826,1,1]]
[[0.01626733435892,1,1],[0.17129511843478,1,1]]
[[0.01970583506087,1,1],[0.18954543972789,1,1]]
[[0.02091915276236,1,1],[0.205576388025,1,1]]
[[0.02102551451114,1,1],[0.23051024404157,1,1]]
[0,[0.0069640536962477,0.0072235072357162,0.000003634609572387243,0.00000999993949,0.00000999997451],112]
[1,[0.0038641964568928,0.0038641964568928,5.94641756950093e-7,0.0000100000162,0.00001000003336],112]
[2,[0.0033450522240873,0.003524933702846,1.98737867164637e-7,0.00000999990547,0.00000999996174],96]
[3,[0.0063283011418661,0.0067248893955284,0.000002447708102725685,0.00000999977997,0.00000999985367],88]
[4,[0.0071063044969164,0.0074872059822273,0.000004036141669929199,0.00000999999203,0.00000999865283],120]
[5,[0.0056297281955321,0.0056297281955321,0.000001610844504652578,0.00000998175177,0.00000999970309],112]
```
