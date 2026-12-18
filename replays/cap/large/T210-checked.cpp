// T210 moving reciprocal tail, k16. Adapted R263b. Exact arithmetic. Standard C++20, no fast math. Interval and radial utilities adapted from G202.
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
 auto lo=(LQ(N)*N)/x.b; auto hi=(LQ(N)*N+x.a-1)/x.a; assert(lo>=0 && hi<=numeric_limits<I>::max()); return {I(lo),I(hi)};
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
// offslot moment enclosure
R hinge(R y){return sq(.73)*.33*cb(pos(y-.18)/.55);}
R gy(R y){return y.b<=R(.73).b?hinge(y):y.a>=R(.73).a?sq(y)*mn(.36,.33+.3*(y-.73)):coverAB(hinge(lower(y)),sq(upper(y))*mn(.36,.33+.3*(upper(y)-.73)));}

R hull(R a,R b){return R(a.a,b.b);}
R ab(R v){return mx(v,-v);}
R boundD(R b,R a,R i,bool low){
 R B=b*a,v=b*i;
 R C=1.26415*v-.2156*B+.00935*sq(B)+.0539*v*B+.88006875*sq(v)-.001375*cb(B)+.007425*v*sq(B)+.013475*sq(v)*B+.10774688*cb(v);
 return -.02175+.08*i-(1+v+(low?.51:.50)*sq(v))*(C+(low?.00000151:-.00000151)-(.125+(low?-.194:.002)*sq(b))*sq(i));
}
long long ct,sk;
int dmax;
int si,ti,yi,zi;
constexpr int SLen=6;
double sc[]={0,.10,.20,.30,.34,.3773590,.416667};
double tc[]={.50,.63,.73,.83,.94,0,.18,.50,.56};
double zc[]={.54,.60,.71333333,.93};
double yc[]={.55,.70,.78,.84,.87,.90,.935,1.0};
R Mlimit(R y){
 return upper(mn(mn(1.302,1.2155-1.885*(y-.90)),y*2));
}
struct Params{
 R s,z,t,b,y,a,M,w,S,n,x,T2,iv,di,m,Q,go,gt,gp,gbar,nu,rho,iv2,vv,shift;
 R kap,ang,dd,VV,UZ,FB,FZ,r,rz,eta,etaz,sl,ac,A0,A1,L0,L1,H0,H1,C0,C1;
 Rad v;
 bool left;
 int setup(Box X){
  s=X[0]; z=X[1]; t=X[2]; b=coverAB(.25083,.25342); y=X[4];x=X[3];
 R xi=(x-.25820)/.1218,tau=xi*(1.35-.35*xi),z0=.93+.03*tau;
 kap=.09*(1.35-.70*xi)/.1218;
 z.b=min(z.b,z0.b);if(!z)return -1;
  a=b*y; M=mn(Mlimit(y),upper(47*sq(a)));
  if((M-sq(z)).b<0)return -1;
  // Every cap is a restriction to a necessary condition
  R tmp=upper((upper(a)*lower(z)+root((M-sq(upper(a)))*(M-sq(lower(z)))))/M);
  if(tmp.b<t.a)return -1;
  t.b=min(t.b,tmp.b);
  w=1-sq(t);S=(z-a*t)/a; n=upper(M/sq(a)-1);
  iv=a-z*t;
  T2=upper(M-sq(z)-sq(iv)/w);
  if(T2.a<0||(sq(S)-n*w).a>0)return -1;
  m=upper(mn(root(w),(lower(S)+root((n-1)*(n*upper(w)-sq(lower(S)))))/n));
  R sh=lower(pos((lower(S)-m)/(n-1)));
  R u=upper((m+2*sh)*upper(w)-(2*m*sh+sq(sh))*lower(S)+m*sq(sh)*n);
  x=coverAB(mx(mx(lower(x),a/z),cb(t)+sq(w)/S),mn(upper(x),cb(t)+u));
  if(!x||m.b<R(.11).a)return -1;
  m=upper(mn(.69,m));
  if(!x)return -1;
  di=t*(t-x);
  R ww=x-cb(t),hh=.12;
  R xx=ss(t)+(m+2*hh)*ww-hh*(2*m+hh)*w+m*sq(hh)*S-sq(x);
  VV=upper(mn(.119025,xx));if(VV.a<0)return -1;
  vv=upper(mn(sq(m)*w/4,VV-sq(di)/w));if(vv.a<0)return -1;
  Q=upper(mn(w*gy(m)/m,u*gy(m)/sq(m)));
  if(m.a>R(.18).b&&m.b<=R(.73).a){
   sh=mn(sh,.17);
   Q=upper(mn(Q,gy(m)*(u-2*sh*lower(w)+sq(sh)*upper(S))/sq(m-sh)));
  }
  if(z.a>=R(.83).b){
   R A=.217,M0=1.302;
   R p=upper((A*lower(z)+root((M0-sq(A))*(M0-sq(lower(z)))))/M0);
   Q=upper(mn(Q,p*hinge(p)+.00146));
   x.b=min(x.b,(cb(p)+.25*(1-sq(p))).b);
   if(!x)return -1;
  }
  Q=upper(mn(.100,Q));
  gt=ti==5?R(0):ti>=6?hinge(t):ti<2?hinge(t):sq(t)*(ti==2?.33+.30*(t-.73):R(.36));
  gp=ti==5?R(0):ti>=6?3*sq(.73)*.33*sq(t-.18)/cb(.55):ti<2?3*sq(.73)*.33*sq(t-.18)/cb(.55):ti==2?2*t*(.33+.30*(t-.73))+.30*sq(t):.72*t;
  gbar=ti==5?R(0):gt/t;
  left=false; assert(s.mid()>(si==5?.377358:sc[si])&&s.mid()<sc[si+1]);nu=1.225;rho=0;
  go=ti==5?R(0):lower(2*nu*gt*sq(w)/sq(t)*(inv(S)+(ti<2&&m.b<=R(.73).a?inv(n*t):R(0))));
  R be=mn(1,(z-.25)/(z0-.25)),be1=1-be,J=.18+.40*be+.30*ss(be);
  r=mn(1,sq(be)*(1+J*be1));
  rz=be/(z0-.25)*(2*(1+J*be1)+be*((.40+1.2*cb(be))*be1-J));
  eta=.20*r*(1-r)*(1-.4*pw(r,5));
  etaz=.20*rz*((1-2*r)*(1-.4*pw(r,5))-2*pw(r,5)*(1-r));
  sl=s; R e=pos(z0-z);
  FB=-e*(2.4-(1-tau)*(.65-3*e));FZ=2.4-(1-tau)*(.65-6*e);UZ=0;
  ang=kap*be;dd=-kap*(FZ+e*(.65-3*e)/.03);
 if(si<5){
   R u=s,cd=.25342*t/.4678,du=u+cd;
   R h=coverAB(frac(u.a,7,10),frac(u.b,7,10));
   R A=coverAB(frac(u.a,91,50),frac(u.b,91,50));
   R I=1.06*sq(.623)/1.58;
   R PL=.2079*A+I*(A-sq(h*u))+.0549*(1-A)/1.82+.2765*(1-A*R(4412940360LL,4412940361LL))/1.82+.0976*(1-A*R(5804771309LL,5804771310LL))/1.82;
   R PH=sq(.735)+u*(sq(.35)*2.65*(1-.125*2.65)-(sq(.735)-sq(.67))*1.18);
   R hup=-.623*h,hgap=.89*h-(1.28-.35*2.65*(1-.125*2.65)),df=-.085-.49295*u;
   A0=r*(.0065-.82*PL+(.06*u-cd)*u*sq(hup))+r*(1-r)*(sq(.085)+du*u*sq(hup));
   A1=-r*sq(u);
   H0=r*PL+(1-r)*PH-eta*u+(-z*FB)-.035;
   H1=r*sq(u);
   L0=rz*(PL-PH-2*((.735-.085*r)*df+r*du*u*hup*hgap))-etaz*u;
   L1=rz*sq(u);
   C0=FZ-UZ-sq(rz)*(sq(df)+u*du*sq(hgap));
   return 1;
 }
 s=inv(s);s.b=min(s.b,R(2.65).b);if(!s)return -1;v=field(s,false); v.hhp=-.35*(1-.25*s);v.ph=sq(.67)+.1225*(1-.125*s)+(sq(.735)-sq(.67))*(1-1.18/s);
  R bs=b*s,bt=bs*t,d=inv(1-bt);
  A0=r*(v.plp-bt*d*sq(v.hlp))+(1-r)*(.1225*(1-.25*s)-d*sq(v.hhp))+r*(1-r)*(sq(v.flp-v.fhp)+d*sq(v.hlp-v.hhp))-(left?eta:R(0));
  A1=r*(left?R(1):-sq(sl));
  H0=r*v.pl0+(1-r)*v.ph-eta*sl+(-z*FB)-.035;
  H1=r*sq(sl);
  L0=rz*(v.pl0-v.ph-2*((v.fhp+r*(v.flp-v.fhp))*v.df+d*(v.hhp+r*(v.hlp-v.hhp))*v.dh))-etaz*sl;
  L1=rz*sq(sl);
  C0=FZ-UZ-sq(rz)*(sq(v.df)+d*sq(v.dh));
  return 1;
 }
 bool verify(R A,R H,R L,R C,R Rl,R Q){
  C=lower(C);
  if(C.a<=0)return false;
  H=lower(H-nu*(t*gt+Q));
  if(H.a<=0)return false;
  R B=lower(H+nu*gbar);
  R N0=FZ-C0, R0=2*ang*N0+dd;
  R om=sq(ang)*N0+sq(R0)/(4*C);
  R D=lower(w*(H+w*nu*gp+2*sq(t)*B)+sq(t)*go-om*w*VV);
  R F=lower(H+2*B-om*VV);if(F.a<=0)return false;
  R kg=m.b<=R(.83).a?R(2.60):R(2);if(m.b<=R(.73).a&&m.a>R(.18).b)kg=3*m/(m-.18);
  R gamma=(ti<2&&m.b<=R(.73).a)?.80:1.;
  R J=2*gamma-sq(4*gamma+rho)/(4*(kg+2*gamma));
  R A1=lower(A+2*w*B+go+nu*Q*J);
  R B1=4*w*t*B-rho*nu*w*gt+2*t*go;
  if(D.a<=0||A1.a<=0)return false;
  double i=iv.mid(),j=di.mid(), k=Rl.mid()/(2*C.mid());
  double pp=i+j*R0.mid()/(2*C.mid()), qq=B1.mid()+j*(Rl.mid()+L.mid()*R0.mid()/(2*C.mid()));
  R la=pt((L.mid()/C.mid()+pp*qq/D.mid())/(1/C.mid()+pp*pp/D.mid()+T2.mid()/F.mid()));
  R ea=-Rl+(la-L)*R0/(2*C);
  R norm=sq(la)*T2+sq(ea)*vv+2*pos(-la*ea)*root(T2*vv);
  R margin=4*A1-sq(la-L)/C-sq(B1-iv*la-ea*di)/D-norm/F;
  if(debug)cerr<<"M "<<M<<" x "<<x<<" n "<<n<<" Q "<<Q<<" m "<<m<<" A "<<A<<" H "<<H<<" L "<<L<<" C "<<C<<" la "<<la<<" margin "<<margin<<"\n";
  return margin.a>0;
 }
 bool pass(){
  R b0=lower(b),b1=upper(b),y0=lower(y),y1=upper(y);
  R dl=lower(-.077761);
  R dh=upper(-.06903);
  R us=0;
  for(R de:{dl,dh})for(R slope:{zi?R(0):R(.035)})for(R qh:{Q,R(0)}){
   R A=A0+A1*de-z*us,H=H0+H1*de,L=L0+L1*de-z*UZ,C=C0;
   if(!verify(A,H,L,C,3*slope*r*sq(sl)+ang*L,qh))return false;
  }
  return true;
 }
};
double scale[]={.02,.006,.014,.0025,.022};
long long cuts[5]={};
bool cover(Box X,int depth=0){
 dmax=max(dmax,depth);
 ++ct;
 Params P;
 if(P.setup(X)<0){++sk;return true;}
 if(P.pass())return true;
 int k=0;double gain=0;
 for(int i=0;i<5;i++){
  double d=scale[i];
  
  double v=(X[i].hi()-X[i].lo())/d;
  if(v>gain)gain=v,k=i;
 }
 if(depth>=60||ct>2000000){
  cerr.precision(11);cerr<<"FAIL ";logb(X);debug=true;P.pass();return false;
 }
 Box Y=X;I mid=X[k].a+(X[k].b-X[k].a)/2;X[k].a=Y[k].b=mid;
 cuts[k]++;
 return cover(X,depth+1)&&cover(Y,depth+1);
}
int main(int argc,char**argv){
 assert(argc>=3);
 for(si=atoi(argv[1]);si<(argc>3?atoi(argv[3]):SLen);si++)for(ti=atoi(argv[2]);ti<(argc>4?atoi(argv[4]):7);ti++){
  assert(ti>=5);
  ct=sk=dmax=0;
  for(zi=0;zi<2;zi++)for(yi=0;yi<7;yi++){
   if(!cover({coverAB(si==5?.377358:sc[si],sc[si+1]),coverAB(.745,.96),coverAB(tc[ti],tc[ti+1]),coverAB(zi?.30:.25820,zi?.38:.30),coverAB(yc[yi],yc[yi+1])}))return 1;
  }
  cout<<si<<" "<<ti<<" "<<ct<<" "<<sk<<" "<<dmax<<" "<<clock()*.000001<<endl;
 }
}

