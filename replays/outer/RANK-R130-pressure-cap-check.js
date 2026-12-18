// R130. Reproduce C caps, displayed as exact integers. Run with node.
const calc=(n,b)=>{
 const K=10n**155n,T=10000000n,d=n-1,F=BigInt;
 function atan(x){let a=0n,p=F(x);for(let i=0;i<150;i++){a+=(i%2?-1n:1n)*(K/(p*F(2*i+1)));p*=F(x*x)}return a}
 let pi=16n*atan(5)-4n*atan(239);
 function rt(n){let r=1n;while(r*r<=n)r*=2n;for(;;){let t=(r+n/r)/2n;if(t>=r)return r;r=t}}
 let pm=rt((pi-4000n)*K/2n),pM=1n+rt((pi+4000n)*K/2n);
 let B=F(b)*1000n,r=F(Math.ceil(1e7*(b/10000+Math.sqrt(b*b/1e8+4*d))/2));while((r-1n)**2n>=(r-1n)*B+F(d)*T*T)r--;while(r*r<r*B+F(d)*T*T)r++;if(r*r<r*B+F(d)*T*T||(r-1n)**2n>=(r-1n)*B+F(d)*T*T)throw "root";
 let u=r*r,v=2n*T*T,w=K,W=K,e=K,E=K,h=K,H=K;
 function up(a,b){return (a+b-1n)/b}
 for(let i=1n;i<360n;i++){w=w*u/(v*i);W=up(W*u,v*i);e+=w;E+=W;let m=w/(2n*i+1n),M=up(W,2n*i+1n);h+=i%2n?-M:m;H+=i%2n?-m:M}
 let err=2n*up(W*u,v*360n);H+=err;h-=err;E+=err;
 let l=(pm-up(r*H,T))*e/K,L=up((pM-r*h/T)*E,K),j=[l,K-up(r*L,T)],J=[L,K-r*l/T];
 for(let i=0;i<d+2;i++){j.push((F(i)+1n)*j[i]-up(r*J[i+1],T));J.push((F(i)+1n)*J[i]-r*j[i+1]/T)}
 let bin=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*F(n+1-i)/F(i);return x};
 let I=0n,Q=0n;for(let i=0;i<=d;i++)I+=bin(d,i)*j[i]*T**F(i)/(r**F(i));for(let i=0;i<d;i++) Q+=bin(d-1,i)*j[i+2]*T**F(i)/(2n*r**F(i));
 let X=0n,Lq=0n;for(let i=0;i<=d-2;i++){X+=bin(d-2,i)*(j[i+4]+j[i+3]*r/(F(d)*T))*T**F(i)/(8n*r**F(i));Lq+=bin(d-2,i)*j[i+3]*T**F(i+1)/(6n*r**F(i+1));}
 let gap=up(10000000n*K,12804034n)-I,C=3n*K-F(d)*T*T*K/(r*r)+up(gap*K,Q),pr=up(1000n*C+K/500n,K);
 
 if(gap<=0n||Q<=0n||X<=0n||j.some(v=>v<0n))throw 'sign'
 let U=0n,V=0n;for(let i=0;i<d;i++){
   U+=up(bin(d-1,i)*J[i+2]*T**F(i),2n*r**F(i));
   if(i<d-1)V+=bin(d-2,i)*j[i+4]*T**F(i)/(8n*r**F(i));
 }
 let Y=up(K*gap,Q);let el=0n;for(let i=0;i<12;i++){el=gap*K*K/(Q*K+X*Y);Y=up(gap*K*K,Q*K+X*el)}
 let L0=3n*K-F(d)*T*T*K/(r*r);
 let alpha=up((L0+Y)*10000n+1n,K);
 let tgt=alpha*K/10000n-L0;
 if(Q*tgt*K+X*tgt*tgt<=gap*K*K)throw 'alpha'
 let g=(Y*1000n/K)*K/1000n;
 // replace L by its computed lower bound (shape coefficient multiplies a nonnegative square)
 let A=Q-Lq+2n*g*V/K,Au=U-Lq+up(2n*g*V,K);
 let beta=up((L0+up(gap*K*K+V*g*g,A*K))*10000n+1n,K);
 let slope=2n*Lq*T*10000n/(r*Au);
 if((beta*K/10000n-L0)*A*K<=gap*K*K+V*g*g || slope*r*Au>2n*Lq*T*10000n||A<=0n)throw 'beta'
 return [n,b,Number(r),Number(alpha),Number(g*1000n/K),Number(beta),Number(slope)]
};
const floors=[[9,0.35531,17.3],[10,0.34923,18.5],[11,0.344,19.7],[12,0.33943,20.8],[13,0.3354,21.9],[14,0.33181,22.9],[15,0.32858,23.9],[16,0.32565,24.9],[17,0.32299,25.9],[18,0.32054,26.8],[19,0.31829,27.7],[20,0.31621,28.6],[21,0.31427,29.5],[22,0.31247,30.3],[23,0.31078,31.2],[24,0.3092,32],[25,0.30771,32.8],[26,0.30631,33.6],[27,0.30499,34.4],[28,0.30373,35.1],[29,0.30254,35.9],[30,0.30141,36.6],[31,0.30033,37.3],[32,0.29931,38],[33,0.29832,38.7],[34,0.29739,39.4],[35,0.29649,40.1],[36,0.29563,40.8],[37,0.2948,41.5],[38,0.29401,42.1],[39,0.29324,42.8],[40,0.29251,43.4],[41,0.2918,44.1],[42,0.29111,44.7],[43,0.29045,45.3],[44,0.28981,45.9],[45,0.28919,46.5],[46,0.2886,47.1],[47,0.28802,47.7]];
for(let [n,b0] of floors)for(let b=25*Math.ceil(400*b0);b<=3800;b+=25)console.log(calc(n,b).join(' '));
