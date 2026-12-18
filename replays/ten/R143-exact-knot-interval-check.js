
const S=10n**101n;
const X=s=>{let [l,r=""]=String(s).split(".");return BigInt(l+r)*10n**BigInt(101-r.length);};
const A=n=>[n,n], divceil=(a,b)=>(a+b-1n)/b, add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>[a[0]*b[0]/S,divceil(a[1]*b[1],S)], rat=(a,k,l)=>[a[0]*BigInt(k)/BigInt(l),divceil(a[1]*BigInt(k),BigInt(l))];
const div=(a,b)=>[a[0]*S/b[1],divceil(a[1]*S,b[0])];
const pow=(a,i)=>{let z=A(S);while(i--)z=mul(z,a);return z;};
const isqrt=n=>{if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};

function atan(n,k){let b=A(0n);for(let i=0;i<k;i++){const d=BigInt(2*i+1)*BigInt(n)**BigInt(2*i+1),t=[S/d,divceil(S,d)];b=i%2?sub(b,t):add(b,t);}const dr=BigInt(2*k+1)*BigInt(n)**BigInt(2*k+1);let e=divceil(S,dr);return [b[0]-e,b[1]+e];}
const pi=sub(rat(atan(5,80),16,1),rat(atan(239,31),4,1));
const norm={9:rat([isqrt(2n*S**3n/pi[1]),isqrt(2n*S**3n/pi[0])+1n],1,105),10:rat(A(S),1,384)};
function pack(n,y){
const z=rat(pow(A(y),2),1,2);let t=A(S),cdf=rat(A(S),1,n),ex=t;
for(let j=1;j<=140;j++){t=rat(mul(t,z),1,j);const u=rat(t,1,n+2*j);cdf=j%2?sub(cdf,u):add(cdf,u);ex=j%2?sub(ex,t):add(ex,t);}
const rem=rat(mul(t,z),1,141);
return {cdf:mul(mul([cdf[0]-rat(rem,1,n+282)[1],cdf[1]],norm[n]),pow(A(y),n)),p:mul(mul([ex[0]-rem[1],ex[1]],norm[n]),pow(A(y),n-1))};
}
const a=X("3.172133329552519447744005107223852035369477214469347502255162"),
d=X("3.00404876582308672639343720488576356304821849320395029130115632081557652"),out=[];
for(let j=0;j<=1;j++){
 const y=a+BigInt(j)*10n**41n,v=d+BigInt(j)*10n**41n, b10=pack(10,y), b9L=pack(9,v-10n**35n),b9R=pack(9,v+10n**35n);
 const ll=sub(b10.cdf,b9L.cdf),rr=sub(b9R.cdf,b10.cdf);
 if(ll[0]<=0n||rr[0]<=0n)throw Error("cdf sign");
 const diff=sub(b10.p,[b9R.p[0],b9L.p[1]]);
 if(j?diff[0]<=0n:diff[1]>=0n)throw Error("knot sign");
 out.push({j,cdfGapsIn1eNeg67:[ll[0],rr[0]].map(x=>Number(x)/1e34),densityDiffIn1eNeg63:diff.map(x=>Number(x)/1e38)});
}
console.log(JSON.stringify(out,null,2));
