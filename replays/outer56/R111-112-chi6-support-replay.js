// Independent exact R111/R112 replay extending R103/R104.
const packed={"h78":[[0.34,2.74,0.942224],[0.35,2.66,0.942224],[0.36,2.58,0.942224],[0.37,2.5,0.942224],[0.38,2.4,0.942224],[0.39,2.32,0.942224],[0.4,2.24,0.942224],[0.41,2.16,0.942224],[0.42,2.08,0.942224],[0.43,2,0.942224],[0.44,1.92,0.942224],[0.45,1.86,0.942224]],"h78z":[[14594409868,22022653709,20591707723,-17333706818,194619983320,-764777994970,1825086959063,-2500000000000,1798997744659,-531155079554,11473,150879640,-1380445056,1790655364,9403831919],[13651279318,19231438514,15730432805,-14055365946,209839208047,-862252359681,1949215341691,-2500000000000,1699649505276,-478631429398,6844,332563776,-3755491947,12264206524,-7790766821],[12734124472,16579371679,15976130939,-37739177366,268072109884,-939907145720,1998694332283,-2500000000000,1674438367950,-465570600674,2815,123627960,-921719285,43854176,9455305244],[11842879669,14258554830,15377618945,-54656344398,323410138828,-1044674028897,2090256417396,-2500000000000,1618005387694,-437826919481,108,13674560,449151538,-5277763323,15976664939],[10739020861,11837934022,13134378375,-60606432760,347096660978,-1103423381174,2151408420769,-2500000000000,1572651389950,-414116841703,658657,-37230637,987443454,-6969574432,17052991712],[9930462558,9935584649,13815784431,-78085302168,410900391351,-1227577584747,2257196621309,-2500000000000,1516041802686,-388061053415,4242,-4242,565530176,-5089771588,13572724234],[9155160247,8318131816,13780533547,-89321078993,456865992821,-1324352535479,2344226283286,-2500000000000,1466047785060,-364454441228,3041,63791961,-160708342,-2189940056,8902000263],[8412112722,6876534274,14259518142,-100941536200,497035837968,-1400186719070,2409972531293,-2500000000000,1427681171780,-346115346186,2680,28237545,143036529,-2897021600,9080921750],[7700479829,5675570405,13672608155,-105097425555,516753580821,-1443751187349,2449920644041,-2500000000000,1404322589102,-334938222515,3171,43527748,-65428102,-1892409465,7135909352],[7020592573,4464315075,15282360007,-118002701725,553430697867,-1502228150571,2495019704264,-2500000000000,1381030787506,-324108430318,4667,17180784,160507804,-2424140951,7289277520],[6372477944,3699930780,11969590602,-96220524734,460339735684,-1261665120893,2106622008126,-2118782724243,1173528554817,-275919788931,7185,39406848,-105361968,-1298342174,5354119387],[5922861274,2915201830,14224415456,-112483685745,516406374054,-1380101865360,2263805982250,-2245366106256,1229361566334,-286047943672,3527,28257728,-15874769,-1468018641,5271256634]],"long":[[7,0.4103,13.3],[8,0.4015,14.5],[9,0.3942,15.6],[10,0.388,16.7],[11,0.3827,17.7],[12,0.3781,18.7],[13,0.374,19.6],[14,0.3703,20.6],[15,0.367,21.4],[16,0.3641,22.3],[17,0.3614,23.1],[18,0.3589,23.9],[19,0.3566,24.7],[20,0.3545,25.5],[21,0.3525,26.3],[22,0.3507,27],[23,0.3489,27.7],[24,0.3473,28.4],[25,0.3458,29.1],[26,0.3444,29.8],[27,0.343,30.5],[28,0.3418,31.1],[29,0.3405,31.8],[30,0.3394,32.4],[31,0.3383,33.1],[32,0.3372,33.7],[33,0.3363,34.3],[34,0.3353,34.9]]}; const load=k=>packed[k];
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

function chk77(row,lower){
let [b0,R,ppos]=load('h78')[row],Rs=I(Math.round(R*1e3)),u=num(1000000n,Rs*Rs),j=num(1000n,Rs),V=load('h78z')[row].map(x=>num(x,10n**10n)),A=V.slice(0,10),H=V.slice(10,15);H.push(sc(-1,plus(...H)));
let mn=[1e9,1e9,1e9,1e9],z0=0;
for(let ix=0;ix<4;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.25,(ix+1)*.25,14);mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,lower?.335:b0,ppos,0],[-1,lower?.335:b0,.92264,1225]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.6:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j); if(sign<0)add(i+1,3,h,-1225)}
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<8;X++){let M=bm(X*.125,(X+1)*.125,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.50],[.50,.78],[.78,.90],[.90,.96],[.96,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn}


for(let i=0;i<packed.h78.length;i++){let lo=[0,1,3].map(k=>Math.min(chk77(i,false)[k],chk77(i,true)[k]));if(lo[0]<=.0001||lo[1]<=.0001||lo[2]<=1e-8)throw Error(JSON.stringify([i,lo]));console.log(JSON.stringify(["short",i+1,lo]));}
const x=norm([0n,1n],1n);let mi=Infinity;
for(let [n,b,L] of packed.long){let X=mul(x,x),Y=mul(X,num(100n,I(Math.round(10*L))**2n)),B=plus(3,sc(-1,mul(num(1,n-1),pw(plus(x,-b),2)))),V=plus(1,mul(2,Y)),F=plus(mul(b,b,V,plus(V,sc(-1,mul(B,Y)))),sc(-1,mul(Y,plus(1,sc(-1,Y)),B,B)));
 let m=Infinity;for(let l=0;l<Math.sqrt(n+1);l+=.25)if(l+.25>b){let h=bern(F,l,l+.25,12);if(h.p.some(p=>1000000n*p<=99n*h.d))throw Error([n,l]);m=Math.min(m,...h.p.map(p=>Number(p*10n**13n/h.d)/1e13));}
 mi=Math.min(mi,m);console.log(JSON.stringify(["long",n,m]));}
console.log("All χ6 short and long support signs passed; min long",mi);

