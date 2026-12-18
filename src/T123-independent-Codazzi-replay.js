// Exact integer Bernstein replay for T123's homogeneous gauge.
const mon=(i,j,c=1n)=>new Map([[i+','+j,c]]),one=mon(0,0),y=mon(1,0),z=mon(0,1);
const add=(...arr)=>{let a=new Map();for(const p of arr)for(const [ij,x] of p)a.set(ij,(a.get(ij)??0n)+x);return a};
const sc=(p,c)=>new Map([...p].map(([ij,x])=>[ij,c*x]));
const mul=(...arr)=>arr.reduce((a,p)=>{
 let q=new Map();for(const [ij,x] of a) for(const [kl,w] of p){
  const [i,j]=ij.split(',').map(Number),[k,l]=kl.split(',').map(Number),key=(i+k)+','+(j+l);
  q.set(key,(q.get(key)??0n)+x*w);
 }return q
},one);
const sq=p=>mul(p,p);
const yz=mul(y,z), A2=add(sc(one,2n),mon(2,0,-3n),mon(3,0,2n),mon(4,0));
const a=add(one,sc(yz,-1n)), o=add(one,sc(z,-1n)), w=add(one,z,sc(y,-2n));
const u=add(sq(o),sc(mul(z,add(A2,sc(z,-2n))),2n),sc(mul(yz,sq(w)),2n));
const twiceB=add(sc(a,7n),sc(mul(a,u),-4n),sc(sq(add(o,sc(mul(yz,w),2n))),-2n));
function bin(n,k){if(k<0||k>n)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b}
function weight(a,i,k){
 let x=0n;
 for(let v=0;v<=i;v++)x+=bin(i,v)*BigInt(a)**BigInt(i-v)*bin(k,v)*(10n/bin(5,v));
 return x*4n**BigInt(5-i);
}
function gcd(a,b){return b===0n?a:gcd(b,a%b)}
const den=2n*(10n*4n**5n)**2n;
const output=[];
for(let a=0;a<4;a++){
 const row=[];
 for(let b=0;b<4;b++){
  let min;
  for(let k=0;k<=5;k++)for(let l=0;l<=5;l++){
   let val=0n;for(const [ij,c] of twiceB){
    if(c===0n)continue;const [i,j]=ij.split(',').map(Number);
    if(i>5||j>5)throw Error("degree");
    val+=c*weight(a,i,k)*weight(b,j,l);
   }if(min===undefined||val<min)min=val;
  }
  if(min<0n)throw Error("Bernstein failure");
  const d=gcd(den,min);row.push((min/d)+"/"+(den/d));
 }output.push(row.join(" "));
}
console.log(output.join("\n"));
