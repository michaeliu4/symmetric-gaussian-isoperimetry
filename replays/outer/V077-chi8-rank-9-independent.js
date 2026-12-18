// Independent exact BigInt sign verification V077. Run with node.
// Witness arrays use published V077 data; large integers are strings.
// Decimal constants converted to rationals using their JS string form.
// No floating values enter sign decisions in the radial/angular replay.
// Supports, cap and witness preconditions are separate analytic inputs.
const data=[[[0,2.02,0.37,0,0],["871256997479","-67371040194","-473765998030","12669172112","202565577054","-12476354716","-62605341157","25190037558","-2958774447","-33159567376","15224006415","-6466263906","3773794372","-1002216799",-47659190,37401141,-240425580,"2103154032","-6859738975","4852450519",103572596,"-1080282614",246758960,"-25177191274","-106927634657","-75659850759","292918584728","-164393485645","26658591636",900261938,"4933264353","-4938631823","3622804650","-1849000937",336457062,"-1005633154",-887176954,"2636814462","-2572643268","1062623448",-151815704,"84260692285","15848981653533"],[0,"26843473583375888","573478597281476","-28957140356424564","-13845800598724226","19584835077146608","19100114337891520","-2920103399580142","-16261781684255236","-8048404020047552","17130637168849808","-128666968831425","-8281932103495297","4674867693045071","-1061208800417445","89886886570522","945538185648787","6526103342260353","-1214463060361832","-14125742674959490","9261673837536720","5408159235299122","-1388548679369083","-14009020053104890","10892550886736618","10346660139713042","-22069027275000208","16201957016389514","-6418431899584369","1444315868818984","-171800841848389","8215658236343",0,0,"30000000000000",0,0,0,0,0,0,0,0,"319683301083320","269022110480334","-293623157677362","647948866098579","-1760738415094909","3236573856524326","-3667270893248862","2470075054032542","-1008826265787395","252783684813116","-37067989358248","2505712624745","-100000000000000000","-100000000000000000","67413583317523120"]],[[0.37,2.05,0.37991,0.0021,0.1],["859071846516","-93580296676","-459572844282","46513549767","178130485089","-10446135359","-61347706258","25215497000","-3026412920","-33908154553","14796720866","-5591961401","3760493522","-1345981417",97669997,19384118,-590599897,"1565279120","-6336048842","5316914573",-539867941,-910389399,242485374,"-24891478235","-95776307867","-53198150478","249363024833","-144796263394","24005648986",874457366,"5354770145","-4722507845","3207192390","-1780019438",348932379,-929128019,-669903725,"1900526672","-1968939268",897875108,-140419252,"101068099377","13730295948255"],["-103394107093817","26984726423374276","1582445910495448","-29876959844793260","-15425743431638230","22148696031126396","18364776979942416","-6490117081768075","-12167156240852788","-6656672453249526","12356568585645746","2877156229793410","-8896905429427042","4573804974873703","-999918072704606","82765866044735","893927584463484","6216701257565794","-1755274246710020","-11568145548399854","6388608524680703","6824116368592087","773511657441606","-17108034204792694","9838803688782010","14382422804148976","-24872686368953840","16891233129214978","-6319002271856944","1346572196695924","-150330623969014","6560969299879","29999999999914",232,-275,187,-79,21,-4,0,0,0,0,"315325807409693","256461318253629","-351376230956705","647171999510299","-1173712532772022","1187446045169819","-884190426665488","616734518110403","-381177297963476","161195428024483","-37440380475077","3533852399771","-66758718232952672","341465478535203","68823586624417336"]]];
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
const check=(idx,ym=0,yM=15)=>{
let [[b0,h,b1,om0,bx],a,c]=data[idx];
let {p,x:r,add:A,mul:M,neg:N,sub:S,div:D,pow:P,dx,int,subx,f,bcoef,bern,pp,round,rat,I}=toolsPoly;
let scal=10n**192n,fl=(a,b)=>a>=0n?a/b:(a-b+1n)/b,seq=[0,1,2,3,4,5,6,7,8],Lag=seq.map(i=>seq.filter(j=>i!==j).reduce((v,j)=>M(v,D(S(M(1-j,r),j),i-j)),1)),trans=v=>seq.map(i=>A(...v.map((z,j)=>M(z,D(Lag[j].N[i]??0n,Lag[j].D*[1n,8n,28n,56n,70n,56n,28n,8n,1n][i])))));
let R=p("3.011659596728689179279355859120997148643030481633119034475603"),be=S(R,D(8,R)),knot=!b0;
if(knot)b0=be;a=a.map(z=>D(I(z),10n**12n));c=c.map(z=>D(I(z),10n**17n));
let J1=A(r,3),E=P(J1,12),J=M(E,E),t=M(r,r),F0=M(t,J),U=M(4,S(r,R));
function field(a,m){let x=A(...a.map((u,i)=>M(u,P(U,i),P(J1,m-i))));let dx0=S(M(dx(x),J1),M(x,m)),z=subxDiv(dx0);return [x,z]}
function subxDiv(x){let w=[...x.N];for(let i=w.length-1;i>=1;i--)w[i-1]-=3n*w[i];if(w.shift()!==0n)throw 'div';return rat(w,x.D)}
let cstar=D("0.797884560802865355879892119868763736951717262329869315331851659341315851798603677",105),anchor=p(".5691707222185276413118728935851370106729996655255982202569347778396858867");
function gf(y){let x=D(N(P(y,2)),2),a=1n,b=1n,dc=1n,ss=1n,m=I(y===R||y<4?139:849);for(let i=m;i>0n;i--){b*=i*x.D;a=x.N[0]*a+b;if(y!==R){dc*=9n+2n*i;ss=ss*x.N[0]*(9n+2n*i-2n)+dc*b}}
let g=round(M(cstar,D(a,b)),75),F=y===R?0n:round(S(M(cstar,P(y,9),D(ss,9n*dc*b)),anchor),75);return [g,F]}
let gr=gf(R)[0],pp0=M(P(R,8),gr),J0=A(S(P(R,2),M(b0,R)),1),Um0=A(.75,D(M(9,S(R,.75)),J0)),Um1=D(M(9,S(R,.75),R),P(J0,2));
function jet(y){let [g,F]=gf(y),z=[g,N(M(g,y))];for(let i=2;i<38;i++)z.push(D(N(A(M(y,z.at(-1)),z.at(-2))),i));
let q=subx(p(z),S(r,y));if(y===R){let w=10n**100n,cr=rat(q.N.map(v=>fl(w*v,q.D)),w),fix=S(q,cr);q=A(cr,subx(fix,R),M(S(r,R),subx(dx(fix),R)))}
let L=M(P(t,4),q),W=int(L);return [M(r,L),A(F,S(W,subx(W,y)))]}
function grid(l,h){
let n=128; l=p(l); h=p(h);let d=l.D*h.D,x=l.N[0]*h.D,y=h.N[0]*l.D;
let den=[1n],cm=[1n];for(let k=1;k<=n;k++){cm[k]=cm[k-1]*I(n+1-k)/I(k);den[k]=den[k-1]*d}
let aa=[];for(let i=0;i<=n;i++){let F=[1n,I(n-i)*x+I(i)*y];for(let j=1;j<n;j++)F.push(((F[1]-I(j)*(x+y))*F[j]+I(n-j+1)*x*y*F[j-1])/I(j+1));aa.push(F.map((v,j)=>(v*scal)/(den[j]*cm[j])))}return aa}
let tap=(a,k)=>{let u=M(p(a),P(S(1,D(r,4)),k));return field(u.N.map(z=>D(z,u.D)),12)};
let [Y,Y1]=field(c.slice(0,16),24),[eta,e1]=field(c.slice(16,32),24),[v,v1]=field(c.slice(32,43),24),[w,w1d]=field(c.slice(43,55),24),[w2,w1,th]=c.slice(55),[phi,dp]=field([0,...a.slice(0,9)],12),[Ps,Ps1]=field([0,...a.slice(9,16)],12),[Py,Py1]=tap(a.slice(16,23),5),[Pi,Pi1]=tap(a.slice(23,29),3),[Si,Si1]=tap(a.slice(29,35),4),[Zi,Zi1]=tap(a.slice(35,41),6),
[al,lam]=a.slice(41),C=knot?D(M(a[0],4),M(A(R,3),pp0)):p(1),vp=knot?field(c.slice(34,43),24)[0]:v;
let delta=D(P(S(b1,b0),2),4),price=M(lam,P(al,2),.551636,"13/36",.044),pen=D(M(13,lam),M(22,S(lam,1))),us=seq.map(i=>S(r,M(i,S(r,h)))),cm=us.map(u=>[A(phi,M(S(r,u),Pi)),A(dp,M(S(r,u),Pi1),Pi),A(Ps,M(S(r,u),Si)),A(Ps1,M(S(r,u),Si1),Si),A(Py,M(S(r,u),Zi)),A(Py1,M(S(r,u),Zi1),Zi)]);
let pts=knot?[[h,2.6,2.1],[R,2.6,R],[R,3.5,R]]:[[h,2.5,2],[2.5,3.5,3]];for(let i=4;i<=18;i++)pts.push([i-.5,Math.min(i+.5,18.2),i]);
let rs=[b0,b1].map(b=>{let d0=knot?A(be,D(M(S(b,be),c[1],4),M(A(R,3),pp0))):A(b,w1,M(S(b,be),w2));let rows=[[0,"1/7"],["1/32","15/112"],["3/32","1/8"],[1,"1/8"]].map(([K,el])=>{
return us.map((u,i)=>{let H=S(u,b),G=S(t,P(u,2)),ap=A(M(t,S(1,M(b,u))),M(S(t,9),u,u)),Q=(F,dF)=>S(M(ap,F),M(r,G,dF)),T=knot?A(P(S(r,R),2),S(r,u)):p(1),[PH,PHr,PS,PSr,PY,PYr]=cm[i],grad=(p0,p1)=>M(t,G,A(P(S(p0,M(r,K,H,p1)),2),M(u,u,H,H,K,S(1,K),p1,p1))),av=A(D(grad(PHr,Pi),44),D(M(18,pen,grad(S(PSr,M(u,PY)),Si)),.7)),dv=A(M(u,A(PH,M(18,PS),M(-1,E,P(R,3),S(b,be),a[16]),M(r,S(M(8,u),M(t,H)),PY))),M(G,A(M(2,r,PY),M(t,PYr),M(-1,r,t,K,H,Zi))));
let x=S(M(u,A(Q(Y,Y1),M(S(r,u),Q(eta,e1)),M(P(S(r,u),2),Q(w,w1d)),M(G,S(M(t,K,H),r),A(eta,M(2,S(r,u),w))),M(-1,F0,T,.000001))),M(th,t,av)),xx=M(u,A(S(M(t,v,S(M(el,u,S(P(H,2),delta)),H)),M(r,v1,K,H,G)),M(F0,S(1,M(th,price,A(G,P(S(u,R),2),D(A(M(2,bx,S(S(u,Um0),M(Um1,S(b,b0)))),P(bx,2)),M(9,.044))))))));return [x,xx,dv]})});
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
for(let [b,d0,rows] of rs){let d0s=N(M(al,E,A(M(S(1,M(b,.75)),A(W,D(N(L),9),D(M(R,pp0),9))),D(M(.75,P(R,2),pp0),9)))),d1s=D(M(al,E,.75,L,t),9),fs=us.map(u=>A(M(u,d0s),d1s));
let vals=[om0,.00513].map(om=>{let cost=S(M(2,om0,om),M(om0,om0)),poly=M(F0,A(N(pp0),M(d0,W),M(S(.36251479,d0),om),M(S(1.5,th),cost),M(th,S(M(2,om,C,W),P(W,2)))));return trans(us.map((u,i)=>M(u,u,A(poly,M(2,t,th,E,cm[i][0],S(W,om)))))).map(lower)});
for(let [k,x] of rows.entries()){let base=trans(x.map(([a0,a1,dv],i)=>S(A(a0,M(L,a1)),D(M(t,th,pen,P(A(dv,fs[i]),2)),.3)))).map(lower);
for(let [im,val] of vals.entries()){let arr=val.map((x,i)=>x.map((a,j)=>a+base[i][j]));if(knot&&y===R&&!im){arr[0][0]=0n;arr[0][1]=0n}
if(!rect(arr))bad.push([idx,yid,b===b0,im,k])}
}
}
}
return [idx,vm,lev,rd,cnt,bad.slice(0,3),bad.length]};
for(let i of [0,1]){for(let [l,m] of [[0,4],[5,20]]){let [idx,vm,j,r,n,bad,badCount]=check(i,l,m);console.log(JSON.stringify([idx,l,m,vm,j,r,n,bad,badCount]));if(!vm||badCount)throw Error("check failed")}}
