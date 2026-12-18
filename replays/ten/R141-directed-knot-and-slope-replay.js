
const S=10n**34n;
const X=s=>{let [l,r=""]=String(s).split(".");return BigInt(l+r)*10n**BigInt(34-r.length);};
const A=n=>[n,n], divceil=(a,b)=>(a+b-1n)/b, add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>[a[0]*b[0]/S,divceil(a[1]*b[1],S)], rat=(a,k,l)=>[a[0]*BigInt(k)/BigInt(l),divceil(a[1]*BigInt(k),BigInt(l))];
const div=(a,b)=>[a[0]*S/b[1],divceil(a[1]*S,b[0])];
const pow=(a,i)=>{let z=A(S);while(i--)z=mul(z,a);return z;};
const isqrt=n=>{if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
const pL=X("3.1415926535897932384626433832795028"),pU=X("3.1415926535897932384626433832795029");
const norm={9:rat([isqrt(2n*S**3n/pU),isqrt(2n*S**3n/pL)+1n],1,105),10:rat(A(S),1,384)};
function CDF(n,r){
 const z=rat(pow(A(r),2),1,2);let t=rat(pow(A(r),n),1,n),v=t;
 for(let k=1;k<=60;k++){t=rat(mul(t,z),n+2*k-2,(n+2*k)*k);v=k%2?sub(v,t):add(v,t);}
 const rem=rat(mul(t,z),n+120,(n+122)*61);return mul([v[0]-rem[1],v[1]],norm[n]);
}
function radius(n,m){
 let l=X("3"),r=X("3.18");
 for(let k=0;k<56;k++){const h=(l+r)/2n,[u,v]=CDF(n,h);if(v<m)l=h;else if(u>m)r=h;else throw Error("uncertain bracket");}
 return [l,r];
}
function expBd(y){let t=A(S),z=t;for(let k=1;k<=64;k++){t=rat(mul(t,y),1,k);z=add(z,t);}
 const next=rat(mul(t,y),1,65);
 // All y here are <6, hence the geometric upper tail is <2 next.
 return [z[0],z[1]+2n*next[1]];
}
function at(n,r){const y=A(r);return div(mul(norm[n],pow(y,n-1)),expBd(rat(pow(y,2),1,2)));}
const rho=(n,[l,r])=>[at(n,r)[0],at(n,l)[1]]; // r>=3, beyond both modes
const disp=x=>Number(x)/Number(S), out=[];
for(const m of [".5649667138",".5649667141"]){
 const r9=radius(9,X("0"+m)),r10=radius(10,X("0"+m)),p9=rho(9,r9),p10=rho(10,r10),g=sub(p9,p10);
 if(m.endsWith("38")?g[0]<=0n:g[1]>=0n)throw Error("density crossing");
 if(r9[0]<=X("3.004048765")||r9[1]>=X("3.004048767"))throw Error("radius");
 if(p9[0]<=X(".55309889")||p9[1]>=X(".55309891"))throw Error("density");
 const pressure=(r,d)=>sub(r,div(A(BigInt(d)*S),r));
const B9=[pressure(A(r9[0]),8)[0],pressure(A(r9[1]),8)[1]];
const B10=[pressure(A(r10[0]),9)[0],pressure(A(r10[1]),9)[1]];
if(B10[0]<=X(".3349252")|| B9[1]-B10[0]>=X(".006051"))throw Error("pressure junction");
const gapDen=X("1")-8n*(X(".5649667141")-X(".5"));
const theta=B10[0]-8n*div(A(X(".55309891")-X(".549")),A(gapDen))[1];
if(theta<=X(".265"))throw Error("slope lower");
out.push({m,r9:r9.map(disp),r10:r10.map(disp),rhoDiff:g.map(disp),b9:B9.map(disp),b10:B10.map(disp),thetaLower:disp(theta)});
}
const r9=A(X("3.004048767")),b9=sub(r9,div(A(8n*S),r9))[1];
if(b9>=X(".34097617"))throw Error("pressure");
const bound=mul(A(X(".55309891")),expBd(rat(pow(A(X(".34097617")),2),1,4)));
const width=at(10,X("3"));if(bound[1]>=width[0])throw Error("width strict");
console.log(JSON.stringify({out,bound:disp(bound[1]),width:disp(width[0]),margin:disp(width[0]-bound[1])},null,2));

