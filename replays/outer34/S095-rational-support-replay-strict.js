// Independent exact integral Bernstein replay for S095, run using Node.js.
const packed={"h78":[[0.45,2.38],[0.46,2.29],[0.47,2.22],[0.48,2.14],[0.49,2.06],[0.5,1.99],[0.505,1.95],[0.51,1.915],[0.515,1.875],[0.526,1.83],[0.55,1.82],[0.577,1.81]],"h78z":[[10204170925,13439781935,-24291177111,156240802279,-277447398568,58603461460,557355155980,-990000000000,731352859333,-208269551251,86408,1670396375,-17399788197,58241311117,-66546334457],[9316842673,11489135159,-21267118369,120025284498,-187261920384,-40930088830,606027473965,-990000000000,718094373543,-203981154423,97085,1237276502,-11704460814,34809852824,-33432341988],[8710011327,10142104581,-24729312317,133534433781,-205955854408,-54510970915,642546603545,-990000000000,685614926869,-186481992913,40523,1451438383,-14043330922,43655680677,-46744161000],[8006239822,7978622592,-13247996210,67827178347,-50291008204,-242577810496,750137670551,-990000000000,652367772928,-174828776294,31575,910138932,-8570971066,25259020681,-23669204135],[7331953391,7187726658,-21052417535,104243787094,-121626118916,-191470544605,745737230191,-990000000000,638549035648,-165407896653,31107,1276783942,-12465019791,39406720299,-43797465084],[6766107503,6146920813,-16947209069,72790230456,-42701199113,-283846382280,796231436855,-990000000000,622365972353,-159701219645,4960,1069011806,-9632474771,27967392859,-27930513566],[6445762656,5578055771,-16662286834,73882062608,-42655528990,-299821820962,818082358089,-990000000000,608138534323,-152535901511,14144,996759151,-9684610998,30345421153,-33076004907],[6177464253,5495504948,-19536139776,80457144030,-47003220790,-304255838525,825217705311,-990000000000,603120125046,-150070370792,6362,1156509776,-10572698681,31544125778,-33484215597],[5872326842,5117579975,-19777207057,80384964649,-46735348048,-304654441458,825146777355,-990000000000,603795514503,-150366742664,19955,1119099698,-10250402686,30690185237,-32822888921],[5535064315,5029378118,-22860551465,87415282514,-51930228455,-307332860853,830563039689,-990000000000,599764487485,-148330693506,16432,1274185824,-11027906449,31529286347,-32854148685],[5420268970,4436983986,-17072017697,65520973042,-15066192146,-336888453900,840480327821,-990000000000,599576703776,-148831865662,19225,942103027,-8578527333,25406298945,-26540474059],[5302166478,4121634977,-15027402001,61369527426,-16884755477,-322884906108,826340355385,-990000000000,607006540611,-151896172221,18418,772838332,-7489727679,23354714374,-25182114342]]}; const load=k=>packed[k];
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

function chk77(row,pressure){
let [b0,R]=load('h78')[row],Rs=I(Math.round(R*1e3)),u=num(1000000n,Rs*Rs),j=num(1000n,Rs),V=load('h78z')[row].map(x=>num(x,10n**10n)),A=V.slice(0,10),H=V.slice(10,15);H.push(sc(-1,plus(...H)));
let mn=[1e9,1e9,1e9,1e9],z0=0;
for(let ix=0;ix<4;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.25,(ix+1)*.25,14);if(hh.p.some(y=>100000000n*y<=49n*hh.d))throw Error("S095 prefix floor");mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,pressure,Math.min(.895753,.895753-.72*(pressure-.52132)),0],[-1,pressure,.85,500]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.5:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j); }
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<4;X++){let M=bm(X*.25,(X+1)*.25,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.70],[.70,.92],[.92,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);if(n<=0n)throw Error("support-triangle sign");mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn}


for(let i=0;i<packed.h78.length;i++){let b=packed.h78[i][0];let o=[.4,Math.min(b,.52132),b].map(x=>chk77(i,x));let lo=[0,1,3].map(k=>Math.min(...o.map(v=>v[k])));if(lo[0]<=0||lo[1]<=0||lo[2]<=4.9e-7)throw Error(JSON.stringify([i,lo])); console.log(JSON.stringify([i+1,lo]));}
