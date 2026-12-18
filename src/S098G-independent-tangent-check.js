// Independent integer replay of the S98g tangent algebra.
const mon=(i,j,c=1n)=>new Map([[i+','+j,c]]);
const get=(P,i,j)=>P.get(i+','+j)??0n;
const plus=(...ts)=>{const m=new Map();for(const a of ts)for(const [k,v] of a)m.set(k,(m.get(k)??0n)+v);return new Map([...m].filter(x=>x[1]));};
const sc=(P,c)=>new Map([...P].map(([k,v])=>[k,c*v]));
const mul=(P,Q)=>{const m=new Map();for(const [ij,u] of P){
 const [i,j]=ij.split(',').map(Number);
 for(const [kl,v] of Q){const [k,l]=kl.split(',').map(Number),key=(i+k)+','+(j+l);m.set(key,(m.get(key)??0n)+u*v);}
}return new Map([...m].filter(x=>x[1]));};
function bin(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
function gcd(a,b){return b===0n?a:gcd(b,a%b)}
function fmt(n,d){const q=gcd(n,d);return n/q+"/"+d/q}
const X=plus(mon(0,0),mon(8,1),mon(0,1,-1n));
const U=plus(mon(0,0),mon(1,1,-4n),mon(0,1,4n));
const V=plus(mon(2,0),mon(1,0,-2n),mon(0,0));
const W=plus(mon(10,1,-10n),mon(1,1,100n),mon(0,1,-90n)); // ten times last summand
const output=[];
for(const [cn,cd,g] of [[151n,500n,150n],[1n,2n,202n]]){
 for(const [i,A] of [mon(0,0,20n),plus(mon(0,0,35n),mon(0,1,-30n))].entries()){
  const P=plus(mul(A,U),mul(plus(sc(X,g),mon(0,0,10n),mon(0,1,-10n)),V),W);
  const D=plus(mul(X,mul(P,P)),sc(mul(A,A),-1n)); // scale by 100
  const F=new Map();
  for(let i=0;i<=26;i++)for(let j=0;j<=5;j++){
   let v=0n;for(let k=0;k<=i;k++)v+=BigInt(i+1-k)*get(D,k,j);
   if(v!==0n)F.set(i+','+j,v);
  }
  if(plus(mul(F,V),sc(D,-1n)).size)throw Error("wrong tangent quotient");
  for(let c=0;c<=1;c++){
   let min,positive=0;
   for(let k=0;k<=26;k++)for(let m=0;m<=5;m++){
    let v=0n;
    for(const [ij,r] of F){
     const [i,j]=ij.split(',').map(Number);
     v+=r*cn**BigInt(j)*cd**BigInt(5-j)*bin(c?26-i:i,k)*bin(5-j,m);
    }
    if(v<0n)throw Error("negative coefficient");
    if(v>0n){positive++;if(min===undefined||v<min)min=v}
   }
   output.push("c "+fmt(cn,cd)+" A "+i+" chart "+c+" positive "+positive+" min positive "+fmt(min,100n*cd**5n));
  }
 }
}
const Z=[-3338n,1324n,12007n,4690n,-11993n,-7176n,3662n,2500n];
let min;
for(let k=0;k<=7;k++){
 let sum=0n;
 for(let i=0;i<=7;i++)for(let j=0;j<=Math.min(i,k);j++){
  sum+=Z[i]*bin(i,j)*bin(7-i,k-j)*83n**BigInt(i-j)*127n**BigInt(j)*100n**BigInt(7-i);
 }if(sum<=0n)throw Error("not positive");if(min===undefined||sum<min)min=sum;
}
output.push("degree-seven min "+fmt(min,100n**7n));
console.log(output.join("\n"));
