// R129c supports. Run in node.
const floors=[[9,0.35531,17.3],[10,0.34923,18.5],[11,0.344,19.7],[12,0.33943,20.8],[13,0.3354,21.9],[14,0.33181,22.9],[15,0.32858,23.9],[16,0.32565,24.9],[17,0.32299,25.9],[18,0.32054,26.8],[19,0.31829,27.7],[20,0.31621,28.6],[21,0.31427,29.5],[22,0.31247,30.3],[23,0.31078,31.2],[24,0.3092,32],[25,0.30771,32.8],[26,0.30631,33.6],[27,0.30499,34.4],[28,0.30373,35.1],[29,0.30254,35.9],[30,0.30141,36.6],[31,0.30033,37.3],[32,0.29931,38],[33,0.29832,38.7],[34,0.29739,39.4],[35,0.29649,40.1],[36,0.29563,40.8],[37,0.2948,41.5],[38,0.29401,42.1],[39,0.29324,42.8],[40,0.29251,43.4],[41,0.2918,44.1],[42,0.29111,44.7],[43,0.29045,45.3],[44,0.28981,45.9],[45,0.28919,46.5],[46,0.2886,47.1],[47,0.28802,47.7]];
const short=[[0.29,2.78,15188102311,23942944122,22335759172,-7432283327,158390835008,-706722997557,1788119602645,-2500000000000,1817578164888,-540137202103,32189,227495846,-2923755739,11388044631,-11219234808],[0.3,2.7,14215815406,21100515658,18013177632,-14355424152,182022012157,-763843884752,1846012873964,-2500000000000,1767711412428,-512069615793,26472,55588645,-445111433,-83054041,6013643425],[0.31,2.62,13284422138,18181171259,17912155365,-37508306503,253212111258,-896166691949,1958432709824,-2500000000000,1698773374973,-477186949567,21981,-21981,394179029,-3834286919,11008345248],[0.32,2.54,12385850128,15576296143,17385051178,-54422577168,316246390019,-1033910089817,2087733572691,-2500000000000,1616513588210,-436576094712,18062,-18062,257845992,-2723289018,8467934098],[0.33,2.46,11507817170,13442857067,14843341637,-55457029180,318839750473,-1045576355409,2103097495505,-2500000000000,1600090504030,-426531465056,396250,-21728437,575969062,-4065305441,9946894272],[0.34,2.36,10422541836,11005098563,14145669822,-70521558858,380633757331,-1181682554124,2230946276170,-2500000000000,1521075187412,-388483460008,338039,-18090796,479324434,-3383168229,8277856896],[0.35,2.3,9858344307,9560872668,15003385705,-82506977028,410999321643,-1222871519890,2257559128173,-2500000000000,1510191786009,-383666524151,6182282,-168944556,1719778459,-7317250836,12969298329],[0.36,2.22,9074718522,8066840356,14072023154,-90059229479,450301897490,-1313057785964,2340955825622,-2500000000000,1462260645931,-361240104654,1043485,-42087586,672817615,-3774179952,8029124904],[0.37,2.13,8228988397,6432690137,15317512968,-106214050835,503766558566,-1409994470483,2422283168820,-2500000000000,1417194582589,-340238053340,4073322,-111742539,1149029243,-4993841943,9062653210],[0.38,2.05,7528353405,4981078458,17909207309,-123384697524,548848311678,-1477583372780,2472149236465,-2500000000000,1392934206897,-329294311399,10519398,-227046383,1837578226,-6664264230,10599588992]];
const poly=(()=>{
const I=BigInt;
function gcd(a,b){a=a<0?-a:a;b=b<0?-b:b;while(b){let t=a%b;a=b;b=t}return a}
function rat(N,D=1n){let g=N.length===1?gcd(D,N[0]):1n;while(N.length>1&&N[N.length-1]===0n)N.pop();return {N:N.map(x=>x/g),D:D/g}}
function p(a){if(a.N)return a;if(typeof a==='bigint')return rat([a]);if(Array.isArray(a))return a.reduce((v,b,i)=>add(v,mul(b,pow(x,i))),0n);if(typeof a==='string'&&a.indexOf('/')>=0){let [u,v]=a.split('/');return rat([I(u)],I(v))}let [s,e='0']=a.toString().split('e'),[u,v='']=s.split('.');e=v.length-Number(e);return e<0?rat([I(u+v)*10n**I(-e)]):rat([I(u+v)],10n**I(e))}
const x=rat([0n,1n]);
function add(...a){return a.map(p).reduce((r,b)=>{let g=gcd(r.D,b.D),t=b.D/g,s=r.D/g;return rat(Array.from({length:Math.max(r.N.length,b.N.length)},(_,i)=>(r.N[i]||0n)*t+(b.N[i]||0n)*s),t*r.D)})}
function mul(...a){return a.map(p).reduce((r,b)=>{let N=Array(r.N.length+b.N.length-1).fill(0n);r.N.forEach((v,i)=>b.N.forEach((w,j)=>N[i+j]+=v*w));return rat(N,r.D*b.D)})}
function neg(a){return mul(-1,a)}
function sub(a,b){return add(a,neg(b))}
function inv(a){a=p(a);if(a.N.length!==1)throw 'inv';return rat([a.D],a.N[0])}
function div(a,b){return mul(a,inv(b))}
function pow(a,k){if(k===0)return p(1);if(k===1)return p(a);let b=pow(a,Math.floor(k/2));return k%2?mul(a,b,b):mul(b,b)}
function dx(a){a=p(a);return rat(a.N.length>1?a.N.slice(1).map((n,i)=>n*I(i+1)):[0n],a.D)}
function int(a){a=p(a);let f=1n;for(let i=1;i<=a.N.length;i++)f*=I(i);return rat([0n,...a.N.map((n,i)=>n*(f/I(i+1)))],a.D*f)}
function subx(a,b){a=p(a);return div(a.N.slice().reverse().reduce((u,v)=>add(mul(b,u),v),0n),a.D)}
function f(a){a=p(a);return a.N.map(n=>Number(n*10n**32n/a.D)/1e32)}
function bcoef(a,l,h,d=0){a=p(a);if(!d)d=a.N.length-1;if(a.N.length-1>d)throw d+' < '+(a.N.length-1);let b=subx(a,add(l,mul(sub(h,l),x))),c=b.N.slice();let fac=[1n];for(let i=1;i<=d;i++)fac.push(fac[i-1]*I(i));let res=[];for(let i=0;i<=d;i++){let n=0n;for(let j=0;j<=Math.min(i,c.length-1);j++)n+=c[j]*(fac[i]/fac[i-j])*fac[d-j];res.push(rat([n],fac[d]*b.D))}return res}
function bern(...a){return Math.min(...bcoef(...a))}
function pp(a,s){return Math.min(...f(subx(a,add(x,s))))}
function round(a,d=16){a=p(a);let D=10n**I(d);return rat([(2n*D*a.N[0]+a.D)/(2n*a.D)],D)}
return {I,gcd,rat,p,x,add,mul,sub,neg,inv,div,pow,dx,int,subx,f,bcoef,bern,pp,round}
})();
function decimal(x,K){let a=poly.p(x);if(K*a.N[0]%a.D!==0n)throw "nonintegral";return K*a.N[0]/a.D}
const moment=(n,b)=>{
 const K=10n**155n,T=10000000n,d=n-1,F=BigInt;
 function atan(x){let a=0n,p=F(x);for(let i=0;i<150;i++){a+=(i%2?-1n:1n)*(K/(p*F(2*i+1)));p*=F(x*x)}return a}
 let pi=16n*atan(5)-4n*atan(239);
 function rt(n){let r=1n;while(r*r<=n)r*=2n;for(;;){let t=(r+n/r)/2n;if(t>=r)return r;r=t}}
 let pm=rt((pi-4000n)*K/2n),pM=1n+rt((pi+4000n)*K/2n);
 let B=decimal(b,T),r=F(Math.ceil(1e7*(b+Math.sqrt(b*b+4*d))/2));while((r-1n)**2n>=(r-1n)*B+F(d)*T*T)r--;while(r*r<r*B+F(d)*T*T)r++;if(r*r<r*B+F(d)*T*T||(r-1n)**2n>=(r-1n)*B+F(d)*T*T)throw "root";
 if(n===48){if(r!==70000000n)throw '48'}let u=r*r,v=2n*T*T,w=K,W=K,e=K,E=K,h=K,H=K;
 function up(a,b){return (a+b-1n)/b}
 for(let i=1n;i<360n;i++){w=w*u/(v*i);W=up(W*u,v*i);e+=w;E+=W;let m=w/(2n*i+1n),M=up(W,2n*i+1n);h+=i%2n?-M:m;H+=i%2n?-m:M}
 let err=2n*up(W*u,v*360n);H+=err;h-=err;E+=err;
 let l=(pm-up(r*H,T))*e/K,L=up((pM-r*h/T)*E,K),j=[l,K-up(r*L,T)],J=[L,K-r*l/T];
 for(let i=0;i<d;i++){j.push((F(i)+1n)*j[i]-up(r*J[i+1],T));J.push((F(i)+1n)*J[i]-r*j[i+1]/T)}
 let bin=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*F(n+1-i)/F(i);return x};
 let I=0n,Q=0n;for(let i=0;i<=d;i++)I+=bin(d,i)*j[i]*T**F(i)/(r**F(i));for(let i=0;i<=d-6;i++)for(let k=0;k<5;k++)Q+=bin(d-6,i)*[135n,630n,1125n,920n,297n][k]*j[i+k+2]*T**F(i+k)/(270n*r**F(i+k));
 let gap=up(10000000n*K,12804034n)-I,C=3n*K-F(d)*T*T*K/(r*r)+up(K*gap,Q),pr=up(1000n*C,K);
 if(j.some(x=>x<=0n))throw 'Mills';if(n===48 && I*1279271n<=K*1000000n)throw 'edge';if(gap<0n&&-gap*1000000000n<=K*49n)throw 'hazard';if(gap>=0n&&(12106n*K>=Q*100000n))throw 'curvature';return [n,b,Number(r)/1e7,Number(gap)/1e155,Number(Q)/1e155,Number(C)/1e155,Number(pr)/1000,Q*1000n>121n*K,10000000n*K<I*12804034n];};
const quart=(n,b,L)=>{let {p,x,add:A,mul:M,neg:N,sub:S,div:D,pow:P,dx,bcoef}=poly;let y=D(P(x,2),P(L,2)),B=S(3,D(P(S(x,b),2),n-1)),I=A(1,M(2,y)),q=S(M(b,b,I,S(I,M(B,y))),M(y,S(1,y),B,B));let m=1;for(let j=1;j*j<16*(n+1);j++)m=Math.min(m,...bcoef(q,j/4,(j+1)/4,12).map(z=>{if(z.N[0]*1000000n<=126n*z.D)throw "quartic";return Number(z.N[0]*10n**18n/z.D)/1e18}));return m};
const supports=([b0,R,...V],mode=0,cap=841,bmin=.315,amin=500n,mmin=5080n)=>{
let {p,x:s,add:A,mul:M,neg:N,sub:S,div:D,pow:P,dx,int,subx,f,bcoef,bern,pp,round}=poly;function bmat(l,w,d=64){
let lo=p(l),hi=p(w),cm=lo.D*hi.D,L=lo.N[0]*hi.D,R=hi.N[0]*lo.D;
let den=[1n],ll=[],rr=[];for(let j=1;j<=d;j++){den[j]=den[j-1]*cm*BigInt(j)}for(let i=0;i<=d;i++){ll[i]=L*BigInt(i);rr[i]=R*BigInt(i)}
return u=>{u=p(u);if(u.N.length>d+1)throw "degree";let h=u.N.length-1,z=[u.N[h]],dn=den[h]*u.D;
for(let j=1;j<=h;j++){let c=u.N[h-j]*den[j];z[j]=rr[j]*z[j-1]+c;for(let k=j-1;k>0;k--)z[k]=ll[j-k]*z[k]+rr[k]*z[k-1]+c;z[0]=ll[j]*z[0]+c}
for(let j=h+1;j<=d;j++){dn*=BigInt(j);z[j]=BigInt(j)*z[j-1];for(let k=j-1;k>0;k--)z[k]=BigInt(j-k)*z[k]+BigInt(k)*z[k-1];z[0]*=BigInt(j)}
return z.map(a=>({N:[a],D:dn}))}
}
let hh=V.slice(10).map(x=>D(x,10n**10n));hh.push(N(A(...hh)));let H=p(hh.slice(0,5).map((_,i)=>A(...hh.slice(0,i+1)))),cs=mode?20:4;
let ah=H=>Math.min(...Array.from({length:cs},(_,i)=>Math.min(...bcoef(H,i/cs,(i+1)/cs,14).map(q=>{if(q.N[0]*10000000000n<=q.D*amin)throw "aux";return f(q)[0]}))));
let ans=[ah(H)];for(let eps of [-1,1])for(let b of [bmin,b0]){
let T=Array(11).fill(0).map(()=>Array(4).fill(0));let n=1;
for(let i=0;i<=10;i++){let j=2*i+1,a=i===0?1:D(V[i-1],10000000000);n*=j;T[i][0]=A(T[i][0],M(a,R,R));T[i][1]=M(-eps,R,A(M(b,a),D(M(eps===1?.96920:.95723,i===10&&eps===1?(mode?1.6:1.6):1,P(R,2*i)),n)));T[i][2]=M(j,a);if(i)T[i-1][0]=S(T[i-1][0],M(j,a))}
for(let i=1;i<=6;i++){let j=2*i+1,g=hh[i-1],d=D(M(eps,j,j-1,g),M(R,R));T[i-1][1]=A(T[i-1][1],d);T[i][3]=S(T[i][3],d);if(eps<0) T[i+1][3]=A(T[i+1][3],M(g,cap));T[i][1]=A(T[i][1],M(eps,(eps===1?0:cap)-j,g));T[i][2]=A(T[i][2],D(M(j,b,g),R))}
let mm=1e6,kn=mode?[0,.5,.78,.90,.96,1]:[0,.6,.8,.93,1];
for(let h of [9,24]){
let Q=T.map((r,i)=>r.reduce((v,c,j)=>A(v,M(c,P(s,h===24?Math.max(0,2*i+2-j):j))),0));
for(let k=0;k<cs;k++){let B=bmat(k/cs,(k+1)/cs,14),C=Q.map((_,i)=>B(P(s,i)));for(let j=0;j<=14;j++){let v=Q.reduce((u,c,i)=>A(u,M(c,C[i][j])),0);for(let m=1;m<kn.length;m++){let X=bmat(kn[m-1],kn[m],h)(v),l=X.reduce((r,z)=>z.N[0]<r?z.N[0]:r,X[0].N[0]);if(l*1000000n<=X[0].D*mmin)throw "signed";mm=Math.min(mm,Number(l*10n**18n/X[0].D)/1e18)}}}}
ans.push(mm)}return ans
};
const rows=[[0.3,2.71,14358544871,21533910871,16659464439,-4456458975,160762410886,-734956575056,1824760124442,-2500000000000,1778357998295,-517291103988,22790,135281253,-1319102458,2553685129,5182113156],[0.305,2.67,13887870503,19932048991,17967312178,-24987274194,218641190500,-826736261534,1892122268363,-2500000000000,1745539581771,-502097228430,20458,64636898,-267562357,-2250609560,12037322616],[0.31,2.63,13426677431,18488028627,17022677067,-31101893575,251998216561,-918654587654,1987063128470,-2500000000000,1681288073705,-469807144948,18413,198537545,-1872392079,4226417365,2221012815],[0.315,2.6,13107938497,17568073487,14967281909,-26738054686,241637996024,-911695918743,1987826230135,-2500000000000,1675598396718,-465777568034,12121,226381371,-2223449867,5757575175,-395605754],[0.32,2.56,12648709720,16307498953,15493403634,-40769700199,278890667746,-967124237148,2028985489154,-2500000000000,1651844339682,-453972294320,10340,39563902,-66424497,-2409313846,10586283151],[0.325,2.52,12201862757,15107537014,15069295523,-46576521740,293164484921,-989075425298,2045317749181,-2500000000000,1642240322022,-448850792840,8900,19774690,271209693,-3952840168,12540907406],[0.33,2.48,11756388214,14096853515,13360501417,-44146281947,281295333463,-966652422891,2028119436638,-2500000000000,1646501711984,-449062183878,377435,-21076289,781023141,-5943996959,14983278033],[0.335,2.44,11330769134,12934505981,13794296186,-56888071825,340537049205,-1102970037137,2157169603790,-2500000000000,1569120105483,-412614802535,6798,60398201,-239004128,-1689328465,8490216281],[0.34,2.41,11034044858,12030906521,15776337018,-73241015266,382772324669,-1160340051737,2194497733048,-2500000000000,1554173354181,-406493003671,1658913,-67948773,1100411681,-6549438196,14848928698],[0.345,2.37,10615505468,11112724410,14987663344,-74568470299,386257947911,-1168093216800,2202628102307,-2500000000000,1546808578148,-402080611769,1812827,-74038974,1189851211,-6835549976,14915153190],[0.35,2.33,10206327277,10179822511,15075955191,-79542193600,396923408429,-1182351866803,2213801269993,-2500000000000,1538450791725,-397442014386,4953354,-160602072,1955535464,-9326631250,17817647282]];
for(let r of rows)console.log("R129c "+r[0]+" "+supports(r,1,1560,.297,1660n,495n).join(" "));
