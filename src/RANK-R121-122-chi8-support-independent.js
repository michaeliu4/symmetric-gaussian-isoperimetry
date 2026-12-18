// Independent R121/R122 exact aperture replay.
const packed={"h78":[[0.29,2.78,0.9692],[0.3,2.7,0.9692],[0.31,2.62,0.9692],[0.32,2.54,0.9692],[0.33,2.46,0.9692],[0.34,2.36,0.9692],[0.35,2.3,0.9692],[0.36,2.22,0.9692],[0.37,2.13,0.9692],[0.38,2.05,0.9692]],"h78z":[[15188102311,23942944122,22335759172,-7432283327,158390835008,-706722997557,1788119602645,-2500000000000,1817578164888,-540137202103,32189,227495846,-2923755739,11388044631,-11219234808],[14215815406,21100515658,18013177632,-14355424152,182022012157,-763843884752,1846012873964,-2500000000000,1767711412428,-512069615793,26472,55588645,-445111433,-83054041,6013643425],[13284422138,18181171259,17912155365,-37508306503,253212111258,-896166691949,1958432709824,-2500000000000,1698773374973,-477186949567,21981,-21981,394179029,-3834286919,11008345248],[12385850128,15576296143,17385051178,-54422577168,316246390019,-1033910089817,2087733572691,-2500000000000,1616513588210,-436576094712,18062,-18062,257845992,-2723289018,8467934098],[11507817170,13442857067,14843341637,-55457029180,318839750473,-1045576355409,2103097495505,-2500000000000,1600090504030,-426531465056,396250,-21728437,575969062,-4065305441,9946894272],[10422541836,11005098563,14145669822,-70521558858,380633757331,-1181682554124,2230946276170,-2500000000000,1521075187412,-388483460008,338039,-18090796,479324434,-3383168229,8277856896],[9858344307,9560872668,15003385705,-82506977028,410999321643,-1222871519890,2257559128173,-2500000000000,1510191786009,-383666524151,6182282,-168944556,1719778459,-7317250836,12969298329],[9074718522,8066840356,14072023154,-90059229479,450301897490,-1313057785964,2340955825622,-2500000000000,1462260645931,-361240104654,1043485,-42087586,672817615,-3774179952,8029124904],[8228988397,6432690137,15317512968,-106214050835,503766558566,-1409994470483,2422283168820,-2500000000000,1417194582589,-340238053340,4073322,-111742539,1149029243,-4993841943,9062653210],[7528353405,4981078458,17909207309,-123384697524,548848311678,-1477583372780,2472149236465,-2500000000000,1392934206897,-329294311399,10519398,-227046383,1837578226,-6664264230,10599588992]],"long":[[9,0.35531,17.3],[10,0.34923,18.5],[11,0.344,19.7],[12,0.33943,20.8],[13,0.3354,21.9],[14,0.33181,22.9],[15,0.32858,23.9],[16,0.32565,24.9],[17,0.32299,25.9],[18,0.32054,26.8],[19,0.31829,27.7],[20,0.31621,28.6],[21,0.31427,29.5],[22,0.31247,30.3],[23,0.31078,31.2],[24,0.3092,32],[25,0.30771,32.8],[26,0.30631,33.6],[27,0.30499,34.4],[28,0.30373,35.1],[29,0.30254,35.9],[30,0.30141,36.6],[31,0.30033,37.3],[32,0.29931,38],[33,0.29832,38.7],[34,0.29739,39.4],[35,0.29649,40.1],[36,0.29563,40.8],[37,0.2948,41.5],[38,0.29401,42.1],[39,0.29324,42.8],[40,0.29251,43.4],[41,0.2918,44.1],[42,0.29111,44.7],[43,0.29045,45.3],[44,0.28981,45.9],[45,0.28919,46.5],[46,0.2886,47.1],[47,0.28802,47.7]]}; const load=k=>packed[k];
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
for(let ix=0;ix<20;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.05,(ix+1)*.05,14);mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,lower?.288:b0,ppos,0],[-1,lower?.288:b0,.95723,2304]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.6:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j); if(sign<0)add(i+1,3,h,-2304)}
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<20;X++){let M=bm(X*.05,(X+1)*.05,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.50],[.50,.78],[.78,.90],[.90,.96],[.96,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn}


for(let i=0;i<packed.h78.length;i++){let lo=[0,1,3].map(k=>Math.min(chk77(i,false)[k],chk77(i,true)[k]));if(lo[0]<=.011||lo[1]<=.011||lo[2]<=1e-6)throw Error(JSON.stringify(['failed coefficient check',i+1,lo]));console.log(JSON.stringify(["short",i+1,lo]));}
const x=norm([0n,1n],1n);let mi=Infinity;
for(let [n,b,L] of packed.long){let X=mul(x,x),Y=mul(X,num(100n,I(Math.round(10*L))**2n)),B=plus(3,sc(-1,mul(num(1,n-1),pw(plus(x,-b),2)))),V=plus(1,mul(2,Y)),F=plus(mul(b,b,V,plus(V,sc(-1,mul(B,Y)))),sc(-1,mul(Y,plus(1,sc(-1,Y)),B,B)));
 let m=Infinity;for(let l=0;l<Math.sqrt(n+1);l+=.25)if(l+.25>b){let h=bern(F,l,l+.25,12);if(h.p.some(p=>1000000n*p<=126n*h.d))throw Error([n,l]);m=Math.min(m,...h.p.map(p=>Number(p*10n**13n/h.d)/1e13));}
 mi=Math.min(mi,m);console.log(JSON.stringify(["long",n,m]));}
console.log("All χ8 short and long support signs passed; min long",mi);

