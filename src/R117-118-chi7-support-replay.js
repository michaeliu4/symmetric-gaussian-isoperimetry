// Independent exact R111/R112 replay extending R103/R104.
const packed={"h78":[[0.31,2.8,0.95724],[0.32,2.72,0.95724],[0.33,2.64,0.95724],[0.34,2.56,0.95724],[0.35,2.45,0.95724],[0.36,2.37,0.95724],[0.37,2.29,0.95724],[0.38,2.21,0.95724],[0.39,2.13,0.95724],[0.4,2.05,0.95724],[0.41,1.97,0.95724],[0.411,1.96,0.95724]],"h78z":[[15458211371,24460525879,23000477091,-5594800423,162212765250,-716924589077,1795291981797,-2500000000000,1817974461113,-541700483033,15239,291197046,-3738715511,14531464256,-14190995270],[14480644009,21393640948,20956017488,-27691547056,228267395720,-834137035086,1891483269266,-2500000000000,1755315381661,-509036329342,9705,116154076,-908198593,487983654,7490505024],[13532766239,18489426906,20147319132,-46974836990,286744331451,-948232217987,1992548983794,-2500000000000,1690034657939,-475598184884,5495,6471197,310406423,-3799847116,12356116527],[12618980880,16002385316,17308684767,-49751053252,301270938202,-998946343809,2050707857704,-2500000000000,1643285863477,-450127571950,1746,44418136,-187524773,-1506870651,8147071867],[11340335365,13061955222,15312618106,-62559239941,345756605729,-1093835075747,2141149657119,-2500000000000,1581412728809,-418599929498,563933,-31490631,835020840,-5642008649,13217937133],[10508958139,11058000160,15292101247,-76737461311,395896734321,-1193669877163,2230180240555,-2500000000000,1528189205781,-393012604532,1777104,-72023130,1149181137,-6382511764,13430080739],[9706651284,9212030087,15921056371,-88963271445,428242374259,-1243977641505,2267888994412,-2500000000000,1509039794742,-383827503672,6715942,-184686366,1899272849,-8254505673,14979993981],[8934300937,7707758026,15601353330,-99901172628,478850478936,-1354967853402,2369089232565,-2500000000000,1451210335422,-356919520422,2046296,-69580716,916300275,-4797884021,9992599483],[8201133640,6292714040,16163115498,-110217061445,511205093104,-1412523669358,2418149672774,-2500000000000,1422075559838,-342891492844,7030044,-176193537,1661323404,-6843490130,12029577043],[7497619800,5011951994,17206532798,-121697639817,547931586039,-1476613233731,2469620888564,-2500000000000,1395761171983,-330890367328,7038128,-170726699,1555351200,-6258461837,10839168926],[6826496709,3922287638,17533270554,-125982130725,557321460068,-1489527394321,2479726146848,-2500000000000,1389044462620,-327285411116,8529553,-197347723,1696573473,-6464023891,10690384731],[6744882638,3731623074,18240679500,-129420937608,565086033910,-1499363816161,2486060091954,-2500000000000,1386409508101,-326177890212,11136924,-240974468,1956393490,-7129173595,11398889398]],"long":[[8,0.3799,15.3],[9,0.37266,16.5],[10,0.36653,17.6],[11,0.36127,18.7],[12,0.35667,19.8],[13,0.35261,20.8],[14,0.349,21.8],[15,0.34574,22.8],[16,0.34279,23.7],[17,0.34011,24.6],[18,0.33764,25.5],[19,0.33537,26.3],[20,0.33327,27.2],[21,0.33132,28],[22,0.32951,28.8],[23,0.32781,29.5],[24,0.32621,30.3],[25,0.32471,31.1],[26,0.3233,31.8],[27,0.32196,32.5],[28,0.3207,33.2],[29,0.3195,33.9],[30,0.31836,34.6],[31,0.31727,35.3],[32,0.31623,36],[33,0.31524,36.6],[34,0.3143,37.3],[35,0.31339,37.9],[36,0.31252,38.6],[37,0.31169,39.2],[38,0.31089,39.8],[39,0.31012,40.4],[40,0.30937,41]]}; const load=k=>packed[k];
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
for(let ix=0;ix<200;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.005,(ix+1)*.005,14);mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,lower?.309:b0,ppos,0],[-1,lower?.309:b0,.94221,1849]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.6:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j); if(sign<0)add(i+1,3,h,-1849)}
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<8;X++){let M=bm(X*.125,(X+1)*.125,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.50],[.50,.78],[.78,.90],[.90,.96],[.96,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn}


for(let i=0;i<packed.h78.length;i++){let lo=[0,1,3].map(k=>Math.min(chk77(i,false)[k],chk77(i,true)[k]));if(lo[0]<=.00174||lo[1]<=.00174||lo[2]<=1e-7)throw Error(JSON.stringify(['failed coefficient check',i+1,lo]));console.log(JSON.stringify(["short",i+1,lo]));}
const x=norm([0n,1n],1n);let mi=Infinity;
for(let [n,b,L] of packed.long){let X=mul(x,x),Y=mul(X,num(100n,I(Math.round(10*L))**2n)),B=plus(3,sc(-1,mul(num(1,n-1),pw(plus(x,-b),2)))),V=plus(1,mul(2,Y)),F=plus(mul(b,b,V,plus(V,sc(-1,mul(B,Y)))),sc(-1,mul(Y,plus(1,sc(-1,Y)),B,B)));
 let m=Infinity;for(let l=0;l<Math.sqrt(n+1);l+=.25)if(l+.25>b){let h=bern(F,l,l+.25,12);if(h.p.some(p=>1000000n*p<=99n*h.d))throw Error([n,l]);m=Math.min(m,...h.p.map(p=>Number(p*10n**13n/h.d)/1e13));}
 mi=Math.min(mi,m);console.log(JSON.stringify(["long",n,m]));}
console.log("All χ7 short and long support signs passed; min long",mi);

