// T202. Small blend determinant and rank-one correction, k16. Adapted R263b. Exact arithmetic. Standard C++20, no fast math. Interval and radial utilities adapted from G202.
#include <bits/stdc++.h>

using namespace std;
using I=long long; using LQ=__int128;
constexpr int J=32;constexpr I N=I(1)<<J;
struct R{
 I a,b;
 R():a(0),b(0){}
 R(I A,I B):a(A),b(B){}
 R(int i):a(N*i),b(N*i){}
 R(double v){I k=llround(v*100000000); auto w=N*k; a=(w-99999999)/100000000;b=(w+99999999)/100000000;}
 double lo()const{return (double)a/N;}double hi()const{return (double)b/N;}double mid()const{return (double)(a+b)/(2*N);}
 explicit operator bool()const{return a<=b;}
};
ostream&operator<<(ostream&f,R x){return f<<'['<<x.lo()<<','<<x.hi()<<']';}
R en(I i){return {i,i};}
R lower(R x){return en(x.a);}R upper(R x){return en(x.b);}
R pt(double x){return en(llround(x*N));}
R coverAB(R x,R y){return {x.a,y.b};}
R operator+(R x,R y){return {x.a+y.a,x.b+y.b};}
R operator-(R x){return {-x.b,-x.a};}
R operator-(R x,R y){return {x.a-y.b,x.b-y.a};}
R operator*(R x,R y){
 auto f=LQ(x.a)*y.a,g=LQ(x.a)*y.b,h=LQ(x.b)*y.a,k=LQ(x.b)*y.b;
 return {I(min(min(f,g),min(h,k))>>J),I((max(max(f,g),max(h,k))+N-1)>>J)};
}
R inv(R x){
 if(x.a<1){cerr<<"inv! "<<x<<"\n";abort();}
 return {I((LQ(N)*N)/x.b),I((LQ(N)*N+x.a-1)/x.a)};
}
R operator/(R x,R y){return x*inv(y);}
R sq(R x){R r=x*x;r.a=max(I(0),r.a);return r;}
R cb(R x){return x*sq(x);}
R ss(R x){return sq(sq(x));}
R mx(R x,R y){return {max(x.a,y.a),max(x.b,y.b)};}
R mn(R x,R y){return {min(x.a,y.a),min(x.b,y.b)};}
R join(R x,R y){return {min(x.a,y.a),max(x.b,y.b)};}
R pos(R x){return mx(0,x);}
R cl(R x){return mn(1,pos(x));}
R root(R x){
 if(x.b<=0)return R(0); x=pos(x);
 I a=I(sqrt(x.lo())*N),b=I(sqrt(x.hi())*N);
 while(LQ(a)*a>LQ(x.a)*N)--a;
 while(LQ(b)*b<LQ(x.b)*N)++b;
 return {a,b};
}
R pw(R x,int k){if(!k)return 1;if(k==1)return x;return sq(pw(x,k/2))*(k%2?x:1);}
R frac(I x,int k,int n){
 if(!x)return 0;
 static unordered_map<I,R> cache;I key=x*100+n;
 auto it=cache.find(key);if(it!=cache.end())return it->second;
 auto scaled=[](I v,int p){
   R m=en(v);int shift=0;
   while(m.a<N){m=m*2;--shift;}
   R q=1;int e=0;
   while(p--){
      q=q*m;e+=shift;
      if(q.a>=N*2){q=q*R(.5);++e;}
   }return pair<R,int>(q,e);
 };
 auto [tv,te]=scaled(x,k);
 auto check=[&](I y,int sign){
  if(y<=0)return sign<0;
  auto [v,e]=scaled(y,n);
  int i=e-te;
  if(i>8)return sign>0;
  if(i< -8)return sign<0;
  R a=v*(1<<max(i,0)),b=tv*(1<<max(-i,0));
  return sign>0?a.a>=b.b:a.b<=b.a;
 };
 I y=llround(N*pow(double(x)/N,double(k)/n));I d=8;
 while(!check(y-d,-1)||!check(y+d,1))d*=2;
 return cache[key]=R(max(I(0),y-d),y+d);
}
bool debug=false;
using Box=array<R,5>; // s,beta,x,t,a ; s>4 handled later
void logb(Box v){for(auto r:v)cerr<<r<<" ";cerr<<"\n";}
R pl(R s,initializer_list<double> xx,initializer_list<double> yy,R &dp){
 auto a=xx.begin(),b=yy.begin();int n=xx.size();double m=s.mid();
 for(int j=1;j<n;++j)if(m<a[j]){
 dp=(R(b[j])-b[j-1])/(R(a[j])-a[j-1]);
 return j==1?dp:R(b[j-1])/s+dp*(1-R(a[j-1])/s);
 }
 dp=0;return R(b[n-1])/s;
}
struct Rad{
 R hlp,hhp,flp,fhp,dh,df,ph,pl0,plp,kH,kL,C0,C1,nn,np,nu,rho;
};
Rad field(R s,bool left){
 Rad v{};
 R HP,FP;
 R nu1=pl(s,{0,.60,1,1.06,1.11,1.18,1.23,1.29,1.36,1.44},{0,.444,.984,1.032,1.054,1.079,1.130,1.175,1.208,1.225},v.np);
 v.nu=s*nu1;v.rho=s.mid()<.6?R(1):v.np/nu1;
 if(s.mid()<.6)v.nu=.74*s;
 if(s.mid()>1.44)v.nu=1.225;
 double sm=s.mid();
 bool j=sm>=1.18;
 R qt=sm<2.65?R(1):R(2.65)/s;
 v.hhp=sm<2.65?-.35*(1-.25*s):R(0);
 v.ph=sq(.67)+sq(.35)*qt*(1-.125*mn(s,2.65))+(j?(sq(.735)-sq(.67))*(1-R(1.18)/s):R(0));
 v.fhp=j?.735:.67;
 if(sm>=64){v.nu=1.225;v.rho=0;}
 if(left){
   R up,vp,op;
   auto X={0.,.20,.33,.5,.60,.70,.73,.76,.80,.84,.87,.90,.94};
   R U=pl(s,X,{0,10,10,10,6.45,5.30,5.32,4.87,3.21,1.49,.30,.09,0},up);
   R V=pl(s,X,{0,5.31,5.09,6.16,4.07,3.46,4.08,4.04,2.74,1.11,.03,-.02,0},vp);
   R O=pl(s,{0,.33,.70,.76,.84,.90},{0,.001,-.0023,-.00090,-.00006,0},op);
   v.hlp=-.155-.47*s-.001*up;
   v.dh=.195-(R(.235)+R(.35)*.125)*s-.001*U;
   v.flp=sm<.70?R(.22)-R(.12)/.70:R(.22);
   v.df=sm<.70?v.flp-.67:-.45-R(.12)/s;
   v.pl0=.128+s*(-.024+s*.1039)+.001*V+O;
   // plp - hLP^2 - fLP^2
   R d=.155+.001*up;
   v.plp=.128-sq(d)-sq(v.flp)+.001*vp+op+s*(-.048-.94*d+.0908*s);
 }else{
   R om=sm>=64?coverAB(0,.015625):inv(s); if(sm>=64){v.ph=sq(.67)+sq(.35)*2.65*om*(1-.125*mn(s,2.65))+(sq(.735)-sq(.67))*(1-1.18*om);v.hhp=0;}
   R A=coverAB(frac(om.a,91,50),frac(om.b,91,50));
   R h=coverAB(frac(om.a,7,10),frac(om.b,7,10));
   v.hlp=-.623*h*om;
   v.dh=.89*h*om-1.28*om+.35*qt*(1-.125*mn(s,2.65));
   v.flp=sm<1.015?.22:sm<1.18?.57:.65;
   v.df=sm<1.015?-.45-.12*om:sm<1.18?-.10-.47525*om:-.085-.49295*om;
   R I=1.06*sq(.623)/1.58;
   v.pl0=.2079*A+I*(A-sq(h*om))+.0549*(1-A)/1.82;
   if(sm>=1.015)v.pl0=v.pl0+.2765*(1-A*R(4412940360LL,4412940361LL))/1.82;
   if(sm>=1.18)v.pl0=v.pl0+.0976*(1-A*R(5804771309LL,5804771310LL))/1.82;
   v.plp=.0065-.82*v.pl0+.06*sq(v.hlp);
 }
 return v;
}

double sc[]={0,.20,.33,.50,.60,.70,.72,.73,.76,.80,.84,.87,.90,.94,1,1.015,1.06,1.11,1.18,1.23,1.29,1.36,1.44,1.55,1.90,2.10,2.40};
double zc[]={.25,.4,.6,.65};
int ramp,si,zi,ct,depth,ni;
double ax[]={.14,.217,.221,.225,.229,.233,.237,.241,.245,.25};
bool trial(R s,R z){
 bool left=si<14;
 auto v=field(s,left); R be=(z-.25)/.71,be1=1-be,J=.18+.40*be+.30*ss(be);
 R r0=1+J*be1,r=mn(1,sq(be)*r0),rz0=(2*r0+be*(be1*(.40+1.2*cb(be))-J))/.71;
 R h=1-r,eta0=.20*r0*h*(1-.4*pw(r,5)),etaz0=.20*rz0*((1-2*r)*(1-.4*pw(r,5))-2*pw(r,5)*h);
 R j=left?R(1):inv(s);
 R a=zi?R(ax[ni+1]):R(.25),M=zi?upper(mn(1.302,1.2155-1.885*(R(ax[ni])/.25342-.90))):R(1.302), Z=lower(z), T=zi?mx(.913,mn(1,upper((a*Z+root((M-sq(Z))*(M-sq(a))))/M))):R(1);
 R Td=ramp?mn(T,.973):T;
 R bsT=.25342*s*Td,d=1+bsT/(1-.25342*mn(s*Td,2.1));
 R Ahi=pos(.1225*(1-.25*s)-d*sq(v.hhp));
 R us=0,uz=0;
 if(zi&&si>=18){
  us=si<23?.027*(zi==1?(z-.4)/.2:R(1)):R(0);
  uz=zi==1?.135*(si<23?(s-1.18):R(.37))/s:R(0);
 }
 R Q=.40,J0=0;
 if(!left){
  R w=pos(1-sq(T)),rho=lower(v.rho); 
  Q=.36*(cb(T)+.55*w*root(w));
  J0=2*sq(w)/sq(T)+rho*(8-rho)*w/8;
  J0=mn(.350,J0);
 }
 R C=2.4-sq(rz0*be)*(sq(v.df)+d*sq(v.dh))-uz;
 R reserve=zi?(h*Ahi-z*us)/sq(be):R(0);
 R Lcor=zi?(us+z*uz)/be:R(0);
 R g0=.682,g1=0,g2=0;
 if(zi){
  R den=1+2*sq(T);
  g0=2*(1-sq(T))/(den*sq(be));g1=2*T*(z*T-a)/(den*be);g2=(M+2*sq(a)-sq(z+2*a*T)/den)/12;
 }
 for(R D:{R(-.077761),R(-.07050)}){
  R Y=v.pl0+D*sq(j);
  R A=r0*(v.plp+(left?D:-D*sq(j))-(d-1)*sq(v.hlp))+r0*h*(sq(v.flp-v.fhp)+d*sq(v.hlp-v.hhp))-(left?eta0:R(0))+reserve;
  R L=rz0*(Y-v.ph-2*((v.fhp+r*(v.flp-v.fhp))*v.df+d*(v.hhp+r*(v.hlp-v.hhp))*v.dh))-etaz0*j-Lcor;
  R H0=r*Y+h*v.ph-eta0*sq(be)*j+2.4*z*(.96-z)-.035-(zi?.0125*s:R(0));
  if(C.a<=0)return false;
  for(R m:{R(0),Q}){
   R H=lower(H0-m*v.nu);
   if(H.a<=0)return false;
   R adj=zi?v.nu*m*J0/sq(be):R(0);
   R gamma=zi?pt(clamp((2*C.mid()*g1.mid()-L.mid())/(H.mid()+4*C.mid()*g2.mid()),0.,3.)):R(1.30);
   R val=4*C*(A+adj+H*(g0+gamma*(g1-gamma*g2)))-sq(L+gamma*H);
   if(debug)cerr<<"s "<<s<<" z "<<z<<" T "<<T<<" g "<<gamma<<" D "<<D<<" C "<<C<<" H "<<H<<" A "<<A<<" L "<<L<<" val "<<val<<"\n";
   if(val.a<=0)return false;
  }
 }
 return true;
}

bool tailtrial(R u,R z){
 R be=(z-.25)/.71,be1=1-be,J=.18+.40*be+.30*ss(be);
 R r0=1+J*be1,r=mn(1,sq(be)*r0),rz0=(2*r0+be*(be1*(.40+1.2*cb(be))-J))/.71;
 R h=1-r,eta0=.20*r0*h*(1-.4*pw(r,5)),etaz0=.20*rz0*((1-2*r)*(1-.4*pw(r,5))-2*pw(r,5)*h);
 R a=zi?R(ax[ni+1]):R(.25),M=zi?upper(mn(1.302,1.2155-1.885*(R(ax[ni])/.25342-.90))):R(1.302), Z=lower(z), T=zi?mx(.913,mn(1,upper((a*Z+root((M-sq(Z))*(M-sq(a))))/M))):R(1);
 R Td=ramp?mn(T,.973):T;
 R cd=.25342*Td/.4678,du=u+cd;
 R A18=coverAB(frac(u.a,91,50),frac(u.b,91,50)),h7=coverAB(frac(u.a,7,10),frac(u.b,7,10));
 R Hu=-.623*h7,Gh=.89*h7-(R(1.28)-R(.35)*R(2.65)*(1-R(.125)*R(2.65))),Gh2=sq(Gh);
 R dc2=du*u*sq(Hu),dx2=du*u*Gh2,dx1=du*u*Hu*Gh;
 R d_f=-.085-.49295*u;
 R Hprim=sq(.735)+u*(sq(.35)*2.65*(1-.125*2.65)-(sq(.735)-sq(.67))*1.18);
 R i=1.06*sq(.623)/1.58;
 R Lprim=.2079*A18+i*(A18-sq(h7*u))+.0549*(1-A18)/1.82
         +.2765*(1-A18*R(4412940360LL,4412940361LL))/1.82
         +.0976*(1-A18*R(5804771309LL,5804771310LL))/1.82;
 R Q=.36*(cb(T)+.55*pos(1-sq(T))*root(pos(1-sq(T))));
 R J0=mn(.35,2*sq(1-sq(T))/sq(T));
 R uz=zi==1?.04995*u:R(0);
 R C=2.4-sq(rz0*be)*(sq(d_f)+dx2)-uz;
 if(C.a<=0)return false;
 R Lcor=zi?z*uz/be:R(0);
 R g0=.682,g1=0,g2=0;
 if(zi){
  R den=1+2*sq(T);
  g0=2*(1-sq(T))/(den*sq(be));g1=2*T*(z*T-a)/(den*be);g2=(M+2*sq(a)-sq(z+2*a*T)/den)/12;
 }
 for(R D:{R(-.077761),R(-.07050)}){
  R Y=Lprim+D*sq(u);
  R A=r0*(.0065-.82*Lprim-D*sq(u)+(.06*u-cd)*u*sq(Hu))+r0*h*(sq(.085)+dc2);
  R L=rz0*(Y-Hprim-2*((.735-.085*r)*d_f+r*dx1))-etaz0*u-Lcor;
  R H0=r*Y+h*Hprim-eta0*sq(be)*u+2.4*z*(.96-z)-.035-(zi?.0125*sq(2.65)*u:R(0));
  for(R m:{R(0),Q}){
   R H=lower(H0-m*1.225);
   if(H.a<=0)return false;
   R adj=zi?1.225*m*J0/sq(be):R(0);
   R gamma=zi?pt(clamp((2*C.mid()*g1.mid()-L.mid())/(H.mid()+4*C.mid()*g2.mid()),0.,3.)):R(1.30);
   R val=4*C*(A+adj+H*(g0+gamma*(g1-gamma*g2)))-sq(L+gamma*H);
   if(debug)cerr<<"u "<<u<<" z "<<z<<" T "<<T<<" H "<<H<<" A "<<A<<" L "<<L<<" val "<<val<<"\n";
   if(val.a<=0)return false;
  }
 }
 return true;
}
bool cover(R s,R z,int dep=0){
 ++ct; depth=max(depth,dep);
 if(tailtrial(s,z))return true;
 if(dep>37||ct>2500000){debug=true;tailtrial(s,z);return false;}
 if(s.b-s.a>2*(z.b-z.a)){I m=(s.a+s.b)/2;return cover({s.a,m},z,dep+1)&&cover({m,s.b},z,dep+1);}
 I m=(z.a+z.b)/2;return cover(s,{z.a,m},dep+1)&&cover(s,{m,z.b},dep+1);
}

int main(){
 double uc[]={0,.025,.05,.10,.15,.20,.25,.30,.377359};
 for(si=0;si<8;si++){
  ct=depth=0;for(ramp=0;ramp<2;ramp++)for(zi=0;zi<3;zi++)for(ni=0;ni<(zi?9:1);ni++)if(!cover(coverAB(uc[si],uc[si+1]),coverAB(zc[zi],zc[zi+1])))return 1;
  cout<<si<<" "<<ct<<" "<<depth<<endl;
 }
}
