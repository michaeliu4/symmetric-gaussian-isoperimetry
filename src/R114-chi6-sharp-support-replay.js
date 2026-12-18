// Exact independent six-row replay of Rank R110, extending the R104 Bernstein checker.
const rows=[["x",0.43,0.44,0.93674,2.004,7024131765,5461006382,-6686987402,38411654897,122314237686,-840849294142,1848321772206,-2126659088142,1279674202261,-316982638034,1954,525447534,-7625365465,34210089195,-40640682409],["x",0.44,0.45,0.92944,1.96,6586824889,4564263710,750002548,-3157940362,236376190750,-1058819727969,2170183005469,-2447269668560,1458015334596,-359048633183,19366,206972515,-3790270346,21355739244,-24314293089]];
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

function checkRow(row,bPressure){
let [type,b0,b1,ppos,R,...ints]=row, qmax=200, qmin=.27, Rs=I(Math.round(R*1e3)),u=num(1000000n,Rs*Rs),j=num(1000n,Rs),V=ints.map(x=>num(x,10n**10n)),A=V.slice(0,10),H=V.slice(10,15);H.push(sc(-1,plus(...H)));
let mn=[1e9,1e9,1e9,1e9],z0=0;
for(let ix=0;ix<4;ix++){let w=plus(...H.slice(0,5).map((a,i)=>mul(a,norm([...Array(i).fill(0n),...Array(5-i).fill(1n)],1n)))),hh=bern(w,ix*.25,(ix+1)*.25,14);mn[3]=Math.min(mn[3],...hh.p.map(y=>Number(y*10n**14n/hh.d)/1e14));}
for(let [idx,[sign,b,p,q]]of [[1,bPressure,ppos,qmin],[-1,bPressure,.92264,qmax]].entries()){
 let a=Array.from({length:11},()=>Array(4).fill(0)),add=(k,l,...v)=>a[k][l]=plus(a[k][l],mul(...v));add(0,0,R,R);add(0,2,1);add(0,1,-b,R);
 let fac=1n;for(let i=0;i<=10;i++){fac*=I(2*i+1);add(i,1,-p,pw(R,2*i+1),num(1n,fac),i===10&&sign===1?1.6:1)}
 for(let i=1;i<=10;i++){add(i,0,A[i-1],R,R);add(i,1,A[i-1],-R,b);add(i,2,A[i-1],2*i+1);add(i-1,0,A[i-1],-2*i-1)}
 for(let i=1;i<=6;i++){let h=H[i-1],k=2*i+1;add(i-1,1,h,u,k,2*i);add(i,3,h,u,-k,2*i);add(i,1,h,q-k);add(i,2,h,k,b,j); if(sign<0)add(i+1,3,h,-qmax)}
 for(let tri=0;tri<2;tri++){let m=tri?24:9,B=Array.from({length:11},()=>Array(m+1).fill(0));for(let i=0;i<=10;i++)for(let j=0;j<4;j++)if(2*i+2>=j)B[i][tri?2*i+2-j:j]=sc(sign**j,a[i][j]);let ds=B.flat().reduce((d,x)=>lcm(d,num(x).d),1n),BB=B.map(row=>row.map(x=>num(x).p[0]*(ds/num(x).d)));
 for(let X=0;X<8;X++){let M=bm(X*.125,(X+1)*.125,14),Z=M.p.map(ww=>BB[0].map((_,k)=>BB.reduce((z,V,i)=>z+ww[i]*V[k],0n)));
 for(let [l,r] of [[0,.50],[.50,.78],[.78,.90],[.90,.96],[.96,1]]){let W=bm(l,r,m),den=M.d*W.d*ds;
 for(let w of W.p)for(let z of Z){let n=z.reduce((q,v,i)=>q+v*w[i],0n);mn[idx]=Math.min(mn[idx],Number(10n**14n*n/den)/1e14)}}}
 }
}return mn}


for(let i=0;i<rows.length;i++){const row=rows[i],a=checkRow(row,row[1]),b=checkRow(row,row[2]);const out=[0,1,3].map(k=>Math.min(a[k],b[k]));if(out[0]<=.00194||out[1]<=.00194||out[2]<=1e-7)throw Error(JSON.stringify([i,out]));console.log(JSON.stringify([i+1,...out]));}
