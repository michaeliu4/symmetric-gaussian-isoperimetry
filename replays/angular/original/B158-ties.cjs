console.log(JSON.stringify((function(){
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){[a,b]=[b,a%b]}return a;}
function q(n,d=1n){if(d<0n){n=-n;d=-d}if(n===0n)return [0n,1n];const g=gcd(n,d);return [n/g,d/g];}
function R(x){const s=String(x);if(s.includes(".")){const [u,v]=s.split(".");return q(BigInt((u||"0")+v),10n**BigInt(v.length))}return q(BigInt(s));}
const qa=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const qm=(a,b)=>q(a[0]*b[0],a[1]*b[1]);
const qn=a=>[-a[0],a[1]];
const qd=(a,b)=>q(a[0]*b[1],a[1]*b[0]);
const qp=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n));
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];

const Z=R(0), O=R(1), B=(a,n)=>qm(a,q(BigInt(n)));
const N=x=>Number(x[0])/Number(x[1]);
const float=x=>Number((x[0]*10n**25n)/x[1])/1e25;
const fact=[1n];for(let j=1;j<=90;j++)fact[j]=BigInt(j)*fact[j-1];
function atan(x,n){let s=Z;for(let j=0;j<n;j++)s=qa(s,qd(qp(x,2*j+1),R((j%2?-1:1)*(2*j+1))));return s;}
const a=qd(O,R(5)),v=qd(O,R(239));
const piL=qa(B(atan(a,32),16),B(atan(v,33),-4)),piH=qa(B(atan(a,33),16),B(atan(v,32),-4));
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const S=10n**35n, root=x=>q(isqrt(x[0]*S*S/x[1]),S);
const norm0=[root(qd(R(2),piH)),qa(root(qd(R(2),piL)),q(1n,S))];
function normal(k){let d=1n;if(k%2){for(let j=1;j<k-1;j+=2)d*=BigInt(j);return norm0.map(x=>qd(x,q(d)));}
 d=(2n**BigInt(k/2-1))*fact[k/2-1];return [q(1n,d),q(1n,d)];}
const two=R(2);
function CDF(k,r){const [a,b]=normal(k);let w=qd(qp(r,k),R(k)),m=Z;const f=qd(qp(r,2),two);
 if(!lt(f,R(81)))throw Error("check alternating decrease after truncation");
 for(let j=0;j<80;j++){m=qa(m,j%2?qn(w):w);w=qm(w,qm(f,qd(R(k+2*j),R((j+1)*(k+2*j+2)))));}
 if(m[0]<=0n)throw Error("negative CDF"); return [qm(a,m),qm(b,qa(m,w))];}
function expminus(r,n){const u=qn(qd(qp(r,2),two));if(!lt(qn(u),R(81)))throw Error("alternating range");
 let w=O,s=Z;for(let j=0;j<n;j++){s=qa(s,w);w=qm(w,qd(u,R(j+1)));}return s;}
function density(k,[r0,r1]){const [a,b]=normal(k);if(!lt(R(k-1),qp(r0,2)))throw Error("not decreasing");
 return [qm(qm(a,qp(r1,k-1)),expminus(r1,80)),qm(qm(b,qp(r0,k-1)),expminus(r0,81))];}
const data=[
[16,".548023 4.0017623963 4.0017623966 4.1273841644 4.1273841647",".548024 4.0017641880 4.0017641885 4.1273859561 4.1273859566",".25083684",".25341739",".9658"],
[15,".549663 3.8749198365 3.8749198369 4.0047020485 4.0047020489",".549664 3.8749216296 3.8749216301 4.0047038416 4.0047038421",".25910",".26195",".9637"],
[14,".551483 3.7437997405 3.7437997409 3.8781847740 3.8781847745",".551484 3.7438015351 3.7438015357 3.8781865687 3.8781865692",".26824",".27140",".9612"],
[13,".553517 3.6079374458 3.6079374463 3.7474519881 3.7474519887",".553518 3.6079392422 3.6079392429 3.7474537845 3.7474537852",".27842",".28195",".9583"]];
const roofs=[
[".25341390",".24988991"],[".26194185",".25807000"],[".27139176",".26711000"],[".28193740",".27717000"]];
const out=[];
for(const[k,low,high,p0,p1,r0]of data){let row=[k,p0,p1,r0];
 for(const [j,s]of [low,high].entries()){
  const [m,a,b,c,d]=s.split(" ").map(R);
  for(const [n,l,u]of [[k,a,b],[k+1,c,d]]) if(!lt(CDF(n,l)[1],m)||!lt(m,CDF(n,u)[0]))throw Error("CDF "+k+" "+s);
  const A=density(k,[a,b]),B0=density(k+1,[c,d]);
  const g=j===0? qa(A[0],qn(B0[1])):qa(B0[0],qn(A[1]));
  if(g[0]<=0n)throw Error("tie sign "+k+" "+s);
  row.push(float(g));
  if(j===0){const pm=qa(c,qn(qd(R(k),c)));if(!lt(R(p0),pm))throw Error("lower p");
   const u=qa(a,qn(qd(R(k-1),a))), v=qd(O,a);const [u0,v0]=roofs[16-k];
   if(!lt(R(u0),u)||!lt(v,R(v0)))throw Error("roof "+k); row.push(u0,v0);
  }
  if(j===1){const pm=qa(b,qn(qd(R(k-1),b)));if(!lt(pm,R(p1)))throw Error("upper p");
   const r=qd(O,qa(qp(d,2),R(-k)));if(!lt(R(r0),r))throw Error("angle lower");
   row.push(N(r));
  }
 }
 out.push(row);}
return out;
})(),null,2));

