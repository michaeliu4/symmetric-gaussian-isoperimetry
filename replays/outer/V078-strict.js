// Local audit enhancement: exact rational decisions also for all spectral preconditions and margins. Original preserved.
// Independent exact BigInt sign verification V078. Run with node.
// Witness arrays use published V078 data; large integers are strings.
// Decimal constants converted to rationals using their JS string form.
// No floating values enter sign decisions in the radial/angular replay.
// Supports, cap and witness preconditions are separate analytic inputs.
const data=[[[0.34923,2.215,0.36,0,[2.148,[0.166,0.169,0.17,1.962,1.963,2.004],[0.04562845,-0.17760264,-0.02574657,0.31573486,-0.01062217,0.0269293]]],["894102747551","-81789009813","-481658180473","-53726935259","249482004889","49491359404","-136203335647","51434756835","-6120882489","-34734132280","13640764721","-4527644822","4250039155","-2253391165",439698172,-19688027,-859820777,"2355912004","-6196848687","3124977206","1579111329","-1717657595",358002671,"-24274805350","-90572120387","-93965499161","328813317629","-189718699524","31697242780",898399936,"4726782513","-2741561550","-1489522335","1212747417",-200679356,-967851875,"-1061419072","2920972564","-2849810724","1244496058",-192038582,"48991257032","24543365975881"],["-46900373063635","29785732336224040","541465246443139","-33329431430199908","-12759552706603746","19160567548363384","22632896005288672","2554101421287643","-23962051475199696","-14312394746220194","26949879293810288","-560413353832578","-12569503138070414","7198028660134860","-1653004852157668","141637475847394","956901406652383","5933689450518195","-292000836272258","-17941652942319656","14666065741146190","6883584532092350","-12010087092776358","-9323768212848062","21174052110195680","-3233765777704310","-15747330812752620","15437218119352214","-6846270404261924","1641234588964469","-204908078347675","10347954828832","30000000000000",0,0,0,0,0,0,0,0,0,0,"264729086613768","431623247321238","119992272482542","-289616704689354","-1942616701250672","4540179476372440","-3060783157800341","-836031437915481","2171254674467376","-1158088340043890","268577876979970","-23662388338205","-62884427763537208","-14648060348466","56970852087733512"]],[[0.36,2.125,0.37,0,[2.183,[0.168,0.175,0.176,1.903,1.904,1.976],[0.04361043,-0.14864818,0,0.25634392,-0.0148613,0.00370294]]],["877048364945","-98997483532","-463896042195","7591034613","204481648609","19551420234","-97305968321","37938685297","-4543352550","-33839944800","14107195551","-4138981098","3357820467","-1891097853",417832065,-27244049,-883582486,"2197914151","-5450851867","3462838444",447925530,"-1119555983",260815077,"-24197291340","-86917325760","-59664376335","248345961079","-141468893672","23098117604",767767341,"4716627251","-3189446893",-108209061,242765583,-7453665,-901119133,-775548155,"1761220063","-1639004507",739290511,-118106843,"60103606411","21484172958665"],["-325924609070927","29693794229304792","1151885750433212","-34580053465600448","-14235300183826572","24572706212079600","22543299696672116","-8022080861562708","-20545475307397348","-1966178733698593","16829485031832320","-2252727148404034","-7287980311901715","4573404734726225","-1089166217475985","95277661668792","860343129489222","5878414666837530","-677963276193656","-14471278489205680","7675624140202289","9671051649218390","-5706725354787612","-10613687165588528","9737437924162308","6073901265252705","-13673873989325324","9037901648426788","-2993580252326108","492189955134250","-27257297368237","-1095079519591","30000000000000",0,0,0,0,0,0,0,0,0,0,"291882420799134","297023956011129","-150203582837528","939635390587046","-1746790823922859","-233302582398684","3652203555648465","-4680407101829859","2914039392970342","-987582758748375","173998434575834","-12464697430993","-60864137879096424","884565632507030","60278274439182912"]],[[0.37,2.045,0.37991,0.0021,[2.217,[0.17,0.18,0.181,1.851,1.852,1.954],[0.04367765,-0.14458795,0,0.25246422,-0.01474216,0.00390591]]],["875310307791","-120983890620","-475982231139","68000924748","190365946637","-24960683745","-59838676314","26557411422","-3311366691","-31920541103","14720788472","-3763102262","2384344867","-1525380120",400641827,-34487193,-649371087,"1893399927","-5019252949","3657275717",-83497972,-811574541,203196027,"-30015798590","-91034986673","-20170700553","194530220011","-115684770267","19059930276",780072197,"5041069404","-3650462688",600880252,-162928476,62253072,-665814250,-566642618,"1171799585","-1139469205",527318882,-83843757,"76091166663","18311602332649"],["-989105385783775","28309800004028480","2447151796680205","-32958236330845304","-17471695690096612","22606312458013832","27192883948834772","-3758571620145424","-29069046488924864","-2158341073775902","23201445367085636","-6019081890344079","-6979925467097801","4975728898848801","-1229557422403568","109564278497306","981886455790542","6002126904321787","-1895553329126473","-12418824253769234","7436359604724148","11316530028627738","-11496168696220294","-11144262943353126","21345056824939508","-3781676351565844","-14233991984783168","14478601851523822","-6679284042221710","1685543128974283","-224912850580485","12396534090473","30000000000000",0,0,0,0,0,0,0,0,0,0,"280971808503542","219317524038014","-471601240153133","1650845807842004","-1817783606844236","-1912396036422116","7110633102958086","-8319693036481063","5150991024160410","-1791043924845361","329947202098190","-25084670025536","-64612239651871696","3094731497364755","67567913316175144"]]];
const toolsPoly=(()=>{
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
function round(a,d=16){a=p(a);let D=10n**I(d);return rat([(2n*D*a.N[0]+(a.N[0]<0n?-a.D:a.D))/(2n*a.D)],D)}
return {I,gcd,rat,p,x,add,mul,sub,neg,inv,div,pow,dx,int,subx,f,bcoef,bern,pp,round}
})();
const price=(idx)=>{
let [[b0,h,b1,om0,[c,[a,x1,x2,y1,y2,b],[pA,pa,pd,pg,pq,pj]]]]=data[idx],n=10,d=9,zeta=.72,uc=2.95,ub=3.22,mn=.31;
let {p,x:z,add:A,mul:M,neg:N,sub:S,div:D,pow:P,dx,int,subx,f,bcoef,bern,pp,round,rat,gcd}=toolsPoly;function bmat(l,w,d=64){
let lo=p(l),hi=p(w),cm=lo.D*hi.D,L=lo.N[0]*hi.D,R=hi.N[0]*lo.D;
let den=[1n],ll=[],rr=[];for(let j=1;j<=d;j++){den[j]=den[j-1]*cm*BigInt(j)}for(let i=0;i<=d;i++){ll[i]=L*BigInt(i);rr[i]=R*BigInt(i)}
return u=>{u=p(u);if(u.N.length>d+1)throw "degree";let h=u.N.length-1,z=[u.N[h]],dn=den[h]*u.D;
for(let j=1;j<=h;j++){let c=u.N[h-j]*den[j];z[j]=rr[j]*z[j-1]+c;for(let k=j-1;k>0;k--)z[k]=ll[j-k]*z[k]+rr[k]*z[k-1]+c;z[0]=ll[j]*z[0]+c}
for(let j=h+1;j<=d;j++){dn*=BigInt(j);z[j]=BigInt(j)*z[j-1];for(let k=j-1;k>0;k--)z[k]=BigInt(j-k)*z[k]+BigInt(k)*z[k-1];z[0]*=BigInt(j)}
return z.map(a=>({N:[a],D:dn}))}
}
let GA=1,Z=D(S(c,2),b0),C=A(b1,D(2,b0)),ff=s=>S(A(M(3,s),D(1,s)),C);
let gm=A(pd,D(M(GA,b1,ub,ub),2*n)),J=A(1,M(z,z),M(-b1,z));let list=[S(P(ub,2),A(n-1,M(b1,ub))),S(1,M(mn,ub)),S(ff(a),Z),S(ff(b),Z),S(ff(x1),mn),S(mn,ff(x2)),S(mn,ff(y1)),S(ff(y2),mn),N(pd),pj,gm].map(q=>{q=p(q);if(q.N[0]*q.D<0n)throw Error("exact price precondition");return f(q)[0]});let q0=1;
for(let [lo,hi,dt] of [[a,x2,0],[x1,y2,mn],[y1,b,0],[a,b,Z]]){
let zD=dt?M(z,dt):S(A(1,M(3,z,z)),M(C,z));
let Q=A(M(A(M(S(pA,M(pa,uc)),z),M(pd,S(zD,M(.4,z)))),J,J),M(pa,n,z,z,J),N(M(n,P(S(M(z,S(1,M(zeta,z))),D(M(S(uc,zeta),J),n)),2),z,GA)),M(A(M(pg,z),M(pq,zD)),S(M(n,z,z),J),J),N(M(pj,S(M(n,P(z,4)),M(zD,J)),J)));
let knots=[lo,...Array.from({length:290},(_,j)=>j/100).filter(z=>lo<z&&z<hi),hi];for(let j=1;j<knots.length;j++){let q=bmat(knots[j-1],knots[j],16)(Q);q0=Math.min(q0,...q.map(z=>{if(z.N[0]*100000000n<=z.D)throw Error("exact spectral margin");return f(z)[0]}))}}
return [idx,Math.min(...list),q0,f(gm)[0],list]};
const check=(idx,ym=0,yM=15)=>{
let [[b0,h,b1,om0,bx],a,c]=data[idx];
let {p,x:r,add:A,mul:M,neg:N,sub:S,div:D,pow:P,dx,int,subx,f,bcoef,bern,pp,round,rat,I}=toolsPoly;
let scal=10n**192n,fl=(a,b)=>a>=0n?a/b:(a-b+1n)/b,seq=[0,1,2,3,4,5,6,7,8],Lag=seq.map(i=>seq.filter(j=>i!==j).reduce((v,j)=>M(v,D(S(M(1-j,r),j),i-j)),1)),trans=v=>seq.map(i=>A(...v.map((z,j)=>M(z,D(Lag[j].N[i]??0n,Lag[j].D*[1n,8n,28n,56n,70n,56n,28n,8n,1n][i])))));
let R=p("3.18"),be=S(R,D(9,R)),knot=false;
if(knot)b0=be;a=a.map(z=>D(I(z),10n**12n));c=c.map(z=>D(I(z),10n**17n));
let J1=A(r,3),E=P(J1,12),J=M(E,E),t=M(r,r),F0=M(t,J),U=M(4,S(r,R));
function field(a,m){let x=A(...a.map((u,i)=>M(u,P(U,i),P(J1,m-i))));let dx0=S(M(dx(x),J1),M(x,m)),z=subxDiv(dx0);return [x,z]}
function subxDiv(x){let w=[...x.N];for(let i=w.length-1;i>=1;i--)w[i-1]-=3n*w[i];if(w.shift()!==0n)throw 'div';return rat(w,x.D)}
let cstar=D(1,384),anchor=p(".56917072");
function gf(y){let x=D(N(P(y,2)),2),a=1n,b=1n,dc=1n,ss=1n,m=I(y===R||y<4?139:849);for(let i=m;i>0n;i--){b*=i*x.D;a=x.N[0]*a+b;if(y!==R){dc*=10n+2n*i;ss=ss*x.N[0]*(10n+2n*i-2n)+dc*b}}
let g=round(M(cstar,D(a,b)),75),F=y===R?0n:round(S(M(cstar,P(y,10),D(ss,10n*dc*b)),anchor),75);return [g,F]}
let gr=gf(R)[0],pp0=p(".55163529"),[PA,PB,PC]=bx[2],uc=2.95,ub=3.22;
function jet(y){let [g,F]=gf(y),z=[g,N(M(g,y))];for(let i=2;i<38;i++)z.push(D(N(A(M(y,z.at(-1)),z.at(-2))),i));
let q=subx(p(z),S(r,y));if(y===R){let w=10n**100n,cr=rat(q.N.map(v=>fl(w*v,q.D)),w),fix=S(q,cr);q=A(cr,subx(fix,R),M(S(r,R),subx(dx(fix),R)))}
let L=M(r,P(t,4),q),W=int(L);return [M(r,L),A(F,S(W,subx(W,y)))]}
function grid(l,h){
let n=128; l=p(l); h=p(h);let d=l.D*h.D,x=l.N[0]*h.D,y=h.N[0]*l.D;
let den=[1n],cm=[1n];for(let k=1;k<=n;k++){cm[k]=cm[k-1]*I(n+1-k)/I(k);den[k]=den[k-1]*d}
let aa=[];for(let i=0;i<=n;i++){let F=[1n,I(n-i)*x+I(i)*y];for(let j=1;j<n;j++)F.push(((F[1]-I(j)*(x+y))*F[j]+I(n-j+1)*x*y*F[j-1])/I(j+1));aa.push(F.map((v,j)=>(v*scal)/(den[j]*cm[j])))}return aa}
let tap=(a,k)=>{let u=M(p(a),P(S(1,D(r,4)),k));return field(u.N.map(z=>D(z,u.D)),12)};
let [Y,Y1]=field(c.slice(0,16),24),[eta,e1]=field(c.slice(16,32),24),[v,v1]=field(c.slice(32,43),24),[w,w1d]=field(c.slice(43,55),24),[w2,w1,th]=c.slice(55),[phi,dp]=field([0,...a.slice(0,9)],12),[Ps,Ps1]=field([0,...a.slice(9,16)],12),[Py,Py1]=tap(a.slice(16,23),5),[Pi,Pi1]=tap(a.slice(23,29),3),[Si,Si1]=tap(a.slice(29,35),4),[Zi,Zi1]=tap(a.slice(35,41),6),
[al,lam]=a.slice(41),C=knot?D(M(a[0],4),M(A(R,3),pp0)):p(1),vp=knot?field(c.slice(34,43),24)[0]:v;
let delta=D(P(S(b1,b0),2),4),price=M(lam,P(al,2),.551636,"14/40"),pen=D(M(14,lam),M(24,S(lam,1))),us=seq.map(i=>S(r,M(i,S(r,h)))),cm=us.map(u=>[A(phi,M(S(r,u),Pi)),A(dp,M(S(r,u),Pi1),Pi),A(Ps,M(S(r,u),Si)),A(Ps1,M(S(r,u),Si1),Si),A(Py,M(S(r,u),Zi)),A(Py1,M(S(r,u),Zi1),Zi)]);
let pts=knot?[[h,2.5,2],[R,2.5,R],[R,3,R],[3,3.5,3]]:[[h,2.5,2],[2.5,3.5,3]];for(let i=4;i<=18;i++)pts.push([i-.5,Math.min(i+.5,18.5),i]);
let rs=[b0,b1].map(b=>{let d0=knot?A(be,D(M(S(b,be),c[1],4),M(A(R,3),pp0))):A(b,w1,M(S(b,be),w2));let rows=[[0,"1/8"],["1/36","17/144"],["1/12","1/9"],[1,"1/9"]].map(([K,el])=>{
return us.map((u,i)=>{let H=S(u,b),G=S(t,P(u,2)),ap=A(M(t,S(1,M(b,u))),M(S(t,10),u,u)),Q=(F,dF)=>S(M(ap,F),M(r,G,dF)),T=knot?A(P(S(r,R),2),S(r,u)):p(1),[PH,PHr,PS,PSr,PY,PYr]=cm[i],grad=(p0,p1)=>M(t,G,A(P(S(p0,M(r,K,H,p1)),2),M(u,u,H,H,K,S(1,K),p1,p1))),av=A(D(grad(PHr,Pi),48),D(M(20,pen,grad(S(PSr,M(u,PY)),Si)),.7)),dv=A(M(u,A(PH,M(20,PS),M(-1,E,P(R,3),S(b,be),a[16]),M(r,S(M(9,u),M(t,H)),PY))),M(G,A(M(2,r,PY),M(t,PYr),M(-1,r,t,K,H,Zi))));
let x=S(M(u,A(Q(Y,Y1),M(S(r,u),Q(eta,e1)),M(P(S(r,u),2),Q(w,w1d)),M(G,S(M(t,K,H),r),A(eta,M(2,S(r,u),w))),M(-1,F0,T,.000001))),M(th,t,av)),xx=M(u,A(S(M(t,v,S(M(el,u,S(P(H,2),delta)),H)),M(r,v1,K,H,G)),M(F0,S(1,M(th,price,A(PA,M(PB,S(u,uc)),M(PC,A(D(2,uc),D(N(u),P(uc,2)),D(M(2,P(S(u,uc),2)),M(b1,ub,ub)),-.4))))))));return [x,xx,dv]})});
return [b,d0,rows]});
let min=10n**600n,cnt=0,rd=0,lev=0,vm=true;
function pos(v,k=0){if(v.every(s=>s>=0n)){lev=Math.max(lev,k);cnt++;return true}if(k>14||v[0]<0n||v.at(-1)<0n)return false;let x=[v[0]],y=[v.at(-1)];while(v.length>1){v=v.slice(1).map((s,i)=>(s+v[i])>>1n);x.push(v[0]);y.push(v.at(-1))}return pos(x,k+1)&&pos(y.reverse(),k+1)}
function rect(v,k=0){for(let j=0;j<=128;j++)if(!pos(v.map(a=>a[j]))){if(k>6)return false;
let l=[],r=[];for(let a of v){let x=[a[0]],y=[a.at(-1)];while(a.length>1){a=a.slice(1).map((s,i)=>(s+a[i])>>1n);x.push(a[0]);y.push(a.at(-1))}l.push(x);r.push(y.reverse())}return rect(l,k+1)&&rect(r,k+1)}rd=Math.max(rd,k);return true}
let bad=[];
for(let yid=ym;yid<=Math.min(yM,pts.length-1);yid++){
let [l,m,y]=pts[yid],gg=grid(l,m),[L,W]=jet(y);
function lower(a){if(a.N.length>129)throw 'degree';let t=a.N.map(z=>fl(z*scal,a.D)),c=t.reduce((s,x)=>s+(x<0n?x:0n),0n);return gg.map(g=>{let b=c;for(let j=0;j<t.length;j++)b+=t[j]*g[j];return b})}
vm=vm&&lower(S(vp,D(J,1e5))).every(z=>z>=0n);
for(let [b,d0,rows] of rs){let d0s=N(M(al,E,A(M(S(1,M(b,.72)),A(W,D(N(L),10),D(M(R,pp0),10))),D(M(.72,P(R,2),pp0),10)))),d1s=D(M(al,E,.72,L,t),10),fs=us.map(u=>A(M(u,d0s),d1s));
let vals=[om0,.00513].map(om=>{let cost=S(M(2,om0,om),M(om0,om0)),poly=M(F0,A(N(pp0),M(d0,W),M(S(.36251477,d0),om),M(S(1.5,th),cost),M(th,S(M(2,om,C,W),P(W,2)))));return trans(us.map((u,i)=>M(u,u,A(poly,M(2,t,th,E,cm[i][0],S(W,om)))))).map(lower)});
for(let [k,x] of rows.entries()){let base=trans(x.map(([a0,a1,dv],i)=>S(A(a0,M(L,a1)),D(M(t,th,pen,P(A(dv,fs[i]),2)),.3)))).map(lower);
for(let [im,val] of vals.entries()){let arr=val.map((x,i)=>x.map((a,j)=>a+base[i][j]));if(knot&&y===R&&!im){arr[0][0]=0n;arr[0][1]=0n}
if(!rect(arr))bad.push([idx,yid,b===b0,im,k])}
}
}
}
return [idx,vm,lev,rd,cnt,bad.slice(0,3),bad.length]};
for(let i of [0,1,2]){let p=price(i);console.log(JSON.stringify(p));if(p[1]<0||p[2]<=1e-8)throw Error("price");for(let [l,m] of [[0,6],[7,16]]){let [idx,vm,j,r,n,bad,badCount]=check(i,l,m);console.log(JSON.stringify([idx,l,m,vm,j,r,n,bad,badCount]));if(!vm||badCount)throw Error("check failed")}}
