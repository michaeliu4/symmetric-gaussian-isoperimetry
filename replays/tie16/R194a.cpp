// R194a. Correlated pressure selector; std C++20 g++ -O3; no fast-math required.
// All signs enclosed by fixed integer intervals; optional sqrt hardware seed corrected by integer comparisons.
#include <cmath>
#include <algorithm>
#include <array>
#include <iostream>
#include <cassert>
#include <iomanip>
#include <initializer_list>
using namespace std;
using Z=long long;using WZ=__int128_t;
constexpr Z U=10000000000LL;
Z check(WZ x){if(x>100000000000000000LL||x< -100000000000000000LL)abort();return Z(x);}
Z fl(WZ x,Z y){if(y<=0)abort();return check(x>=0?x/y:-((-x+y-1)/y));}
Z rt(Z x){if(x<0)abort();WZ X=WZ(x)*U;Z z=Z(std::sqrt(double(X)));while(WZ(z)*z>X)--z;while(WZ(z+1)*(z+1)<=X)++z;return z;}
struct I{
 Z l,h;I(int n=0):l(Z(n)*U),h(l){}
 I(Z a,Z b):l(check(a)),h(check(b)){if(b<a)abort();}
 I operator-()const{return I(-h,-l);}
 I& operator+=(I v){l=check(l+v.l);h=check(h+v.h);return *this;}
};
I operator""_q(const char *s){
 Z a=0,b=1;bool dec=false;
 for(;*s;s++){if(*s=='.'){dec=true;continue;} if(*s<'0'||*s>'9')abort();
 a=10*a+(*s-'0'); if(dec)b*=10;}
 if(U%b)abort();a*=U/b;return I(a,a);}
I operator+(I a,I b){return I(a.l+b.l,a.h+b.h);}
I operator-(I a,I b){return I(a.l-b.h,a.h-b.l);}
I operator*(I a,I b){
 WZ x=WZ(a.l)*b.l,y=WZ(a.h)*b.h;
 if(a.l>=0&&b.l>=0)return I(check(x/U),check((y+U-1)/U));
 WZ z=WZ(a.l)*b.h,t=WZ(a.h)*b.l;
 return I(fl(min({x,y,z,t}),U),-fl(-max({x,y,z,t}),U));}
I operator/(I a,I b){if(b.l<=0)abort();return I(fl(WZ(a.l)*U,a.l>=0?b.h:b.l),-fl(-WZ(a.h)*U,a.h>=0?b.l:b.h));}
I root(I x){if(x.h<0)abort();return I(rt(max(0LL,x.l)),rt(x.h)+1);}
I sq(I a){if(a.h<=0)return (-a)*(-a);if(a.l>=0)return a*a;
 Z x=max(-a.l,a.h);return I(0,check((WZ(x)*x+U-1)/U));}
I mi(I a,I b){return I(min(a.l,b.l),min(a.h,b.h));}
I ma(I a,I b){return I(max(a.l,b.l),max(a.h,b.h));}
I mi(initializer_list<I> z){I a=*z.begin();for(auto x:z)a=mi(a,x);return a;}
I ma(initializer_list<I> z){I a=*z.begin();for(auto x:z)a=ma(a,x);return a;}
bool operator>(I a,I b){return a.l>b.h;}
bool operator<(I a,I b){return a.h<b.l;}
bool operator>=(I a,I b){return a.l>=b.h;}
bool operator<=(I a,I b){return a.h<=b.l;}
bool operator==(I a,I b){return a.l==b.l&&a.h==b.h;}
ostream& operator<<(ostream& o,I a){return o<<a.l;}
using Box=array<I,6>; // variables x,p,f,y,xi,r
long count0=0,okg=0,okt=0,kill0=0,depth0=0;
I minv=1;
I high(Box a,Box b){
 const I la=.0643_q, lb=.0629_q, bp=.2535_q,bm=.2508_q, mm=.477_q,gg=.445_q,gg1=.486_q;
 I t=a[0],x=b[0],j=a[1],p=b[1],k=ma({a[2],.39_q/p,t/.353_q}),f=mi(b[2],.870_q/j),h=a[3],y=mi(b[3],.98614_q-t*j/1.723_q),i=a[4],c=b[4],r=b[5];
 I ell=mi(.87_q,p*f),ell0=ma(.39_q,j*k), T=mi(.353_q,x/k);
 if(k>f||h>y||ell<ell0)return 9;
 I B=la*y,B0=lb*h,q=1-B,Q=q-la*p*x;
 I D=(h>=.805_q?1.304_q:(h>=.785_q?1.314_q:1.318_q));
 if(q+ma(1/.88_q*t/f,0._q)>D)return 9;
 I N=.356_q;
 for(I s:{.08_q,.105_q,.125_q,.15_q,.18_q})N=mi(N,ma(.14_q,(3.51_q*s-.3858_q+(.508_q-.25_q*s)*y+.254_q*T/s-.03125_q*h*j*t)/(2.7144_q+3.42_q*s)));
 I eta=sq(q*(1+.465_q*lb)), zz=mi(47*la,D/(h*h))/16+1.75_q*la, u=x*zz*(1-j)/eta;
 I A0=mm*la+(1-N)*u/mm;
 I W=mi(1.228_q,1+(A0+ma((gg*bp-(1-N)*u/mm)*c,(gg*bp-(1-N)*u/mm)*i))/(1-N-A0));
 I w0=mm*lb/ma(.001_q,1-i/W-mm*lb);
 I vw=mi(47*la*sq(y)/16,D/16)+1.75_q*la*sq(y);
 I vv=mi({(D-q)/t-lb*j, 1/.486_q-lb-8.7_q*ma(0._q,w0-.0324_q)+vw*(1-j)/(eta*sq(mm)),(1/k-(1-.486_q*la)*(1-.73_q*bp))/(.73_q*bm*.486_q)+vw*(1-j)/(eta*sq(mm))});
 if(vv*f<1/.88_q-la*ell||vv<0)return 9;
 W=mi(W,1.0324_q+((1/.486_q-lb)+vw*(1-j)/(eta*sq(mm))-(1/.88_q-la*ell)/f)/8.7_q);
 if(W<1+w0)return 9;
 I sig=(W-i)/mm, V=f*vv;
 I jf=(2/1.6825_q*1.13_q),jz=jf*3.2_q;
 I linear=jf*.222_q*root(ell/.935_q),quad=jf*1.915_q-(1+1/.13_q)*sq(.38_q)/.935_q;
 I J0=jf*(1.915_q+.222_q*ell)+sq(linear)/(4*quad)-quad*sq(ma(0._q,a[5]-linear/(2*quad)));
 I h0=ell+r*root(ell/.935_q);
 I obj=sq(1-B*ell),delta=V+la*ell*jz;
 I discr=delta*J0-jz*obj;if(discr<0)return 9;
 I gl=sq(ma(0._q,root(obj*V)-root(la*ell*discr))/delta);
 I gcrit=.2401_q*ell*(1.963_q*V+.740_q*h0);
 for(I eps:{.2_q,.25_q,.28_q,.31_q,.35_q,.40_q}){
 I br=la*ell/eps,wt=(V-br*jz)/(V-.2401_q*ell*2.033_q);
 wt=ma(0,mi(1,wt));
 I extra=(1-wt)*V+wt*.2401_q*ell*2.033_q-br*jz;
 if(obj>(1+eps)*(gcrit*wt+br*J0+ma(extra*gl,extra*.62_q)))return 2;
 }
 I hcap=N/(1-N)*mi(W-1,(gg*bp*c+mm*la*W)/(1-N));
 I cmax=ma(.25_q,(root(4*N*(1-N)+la*N*N)-bm*N)/(2*(1-N)));
 I JH=1+1/(la*y*y+(2*bp*y+cmax)*bp*x/eta);
 I hsq=mi(hcap,sig/(JH*(1+JH*u)));
 I R=sq(root(hsq)+root(u*ma(0._q,sig-JH*hsq)));
 I Dm=mi(D,1-B0+x*(vv+la*p));
 I v=.5_q*x*sq(root(p)+r/root(.935_q*k));
 I EH=la*(x*(p+r*root(p/(.935_q*k)))+y*(B+la*(p*x+v))/1.92_q);
 I Ew=1.61_q-2.38_q*(B0+lb*j*t)+3.8_q*EH,Iw=1/1.61_q+.77_q*(B+la*p*x)/sq(1.61_q)+.17_q*EH;
 I ag=la*(1-j)/q, vp0=root(la*p/2);
 I best=-2;
 for(I h0:{0._q,.20_q,.45_q,.65_q,.85_q,1._q,1.25_q,1.5_q,1.8_q,2._q,2.25_q,2.5_q,2.8_q,3.1_q}){
 I e=h0*root(t);
 I ss=sig+2*e*(vv+la*p+la*y*(y-mm)/t-bm*h*lb*(1+.36_q*j)/gg)/q+sq(h0)*(Dm+la*y*y);
 I b2=ma(0._q,h*(1-lb*0-la*h)-mm*(Dm+la*y*y));
 I b3=ma(0._q,y*(1-lb*y)-mm*(q+(1/.88_q)*t/f+lb*h*h));
 I xf=ma({0._q,root(i)-h0*root(b3),e*root(b2/x)-root(c)});
 ss=mi(ss,(W-2*e*h*lb*(1-p)/(1-B0)+sq(h0)*y*(1-lb*y)-sq(xf))/mm);
 I zU=w0-2*e*B*(1-B*j)/q+sq(e)*lb*h*h*Q/x;
 I gaCost=Ew*ss-1.5_q*ma(0._q,zU)-sq(ma(0._q,e*q-x*ag))/x/Iw;
 I gm=mi(.44_q,.04_q/(bp*root(x*ss)));
 for(I m:{.25_q,.375_q,.5_q,.625_q,.75_q}){
 I lon=m*m*(31.04_q*(R+x*sq(ag))+12.4_q*EH*sig), O=1+e*(1/f-B*p)-((1-m)*bp*root(1.98_q)+m*.259_q-bm*h)*bp*(1-j)/q;
 I D1=(1-m)*root(R),H1=e*e*la*p+.5_q*D1*D1;
 H1+=sq(D1)/6-1.5_q*sq(ma(0._q,D1/3-e*vp0));
 I vr=(e>0?mi(vp0,D1/(2*e)):vp0),H2=1.408_q*(D1*vr-e*vr*vr);
 for(int l=0;l<=5;l++){
 I amp=gm*(1-l*.12_q);
 I rad=(amp*jz/.120_q)*root(H1*k);
 I cost=2*amp*(O-H2)-sq(amp)*(lon+gaCost)-.2401_q*p-.120_q*J0/jz/k-sq(amp)*jz*H1/.120_q;
 cost+=.120_q/jz/k*sq(ma(0._q,rad-root(ma(0._q,J0-jz*gl))));
 if(cost>.000001_q)return cost;best=ma(best,cost);
 }
 }
 }
 return best;
}
I node(Box lo,Box hi,int dep){
 count0++;depth0=std::max(depth0,long(dep)); I z=high(lo,hi);
 if(z>.000001_q){if(z==9)kill0++;else if(z==2)okg++;else{okt++;minv=mi(minv,z);}return z;}
 if(dep>50||count0>2000000){for(auto x:lo)cout<<x<<" ";cout<<": ";for(auto x:hi)cout<<x<<" ";cout<<": "<<z<<endl;return -100;}
 int k=-1;I top=-1;
 for(int i=0;i<6;i++){I x=(hi[i]-lo[i])*(Box{2._q,3._q,1._q,.85_q,1._q,.35_q})[i];if(i==0)x=x*root(.25_q/(lo[0]+.005_q));if(x.h>top.h)top=x,k=i;}
 Box aa=lo,bb=hi;Z mid=(hi[k].h+lo[k].l)/2;aa[k]=bb[k]=I(mid,mid);
 if(node(aa,hi,dep+1)<0)return -100;return node(lo,bb,dep+1);
}
int main(){
 for(auto p:{array<I,7>{.317_q,.38_q,.5_q,.62_q,.70_q,.73_q,.745_q}})for(int j=5;j>=0;j--){
 count0=depth0=kill0=okg=okt=0;minv=1;
 I v=node({.003_q,p[j],.5_q,.5_q,0._q,0._q},{.414_q,p[j+1],1.229_q,.98614_q,.92_q,1._q},1);
 cout<<(j-1)<<" "<<count0<<" "<<depth0<<" "<<kill0<<" "<<okg<<" "<<okt<<" "<<minv<<endl;if(v<0)return 1;
 }}
