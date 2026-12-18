#include <bits/stdc++.h>
using namespace std;
// For C++20 on a standard IEEE binary64 machine, no fast math, FMA contraction off.
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);
inline double plus1(double x) {
 auto w=bit_cast<uint64_t>(x);return x==0 ? 1.e-25:bit_cast<double>(w+(x<0?-1:1));
}
inline double minus1(double x){return -plus1(-x);}
struct I{
 double l,h;
 I(double x=0):l(minus1(x)),h(plus1(x)){}
 I(double a,double b):l(a),h(b){}
 double mid() const {return .5*(l+h);}
 double width() const{return h-l;}
};
constexpr double E=1.e-15;
inline I lo(I x){return {x.l,x.l};}
inline I hi(I x){return {x.h,x.h};}
inline I rv(double l,double h){return {minus1(l),plus1(h)};}
inline I operator-(I v){return {-v.h,-v.l};}
inline I operator+(I a,I b){return rv(a.l+b.l,a.h+b.h);}
inline I operator-(I a,I b){return rv(a.l-b.h,a.h-b.l);}
inline I operator*(I a,I b){auto A=a.l*b.l,B=a.h*b.l,C=a.l*b.h,D=a.h*b.h;return rv(min(min(A,B),min(C,D)),max(max(A,B),max(C,D)));}
inline I inv(I v){assert(v.l>0);return rv(1/v.h,1/v.l);}
inline I operator/(I a,I b){return a*inv(b);}
inline I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
inline I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
inline I abs(I v){return {v.l<=0&&v.h>=0?0:min(abs(v.l),abs(v.h)),max(abs(v.l),abs(v.h))};}
inline I sq(I a){I b=abs(a);return rv(b.l*b.l,b.h*b.h);}
inline I cube(I a){return rv(a.l*a.l*a.l*(a.l<0?1+E:1-E)-1.e-22,a.h*a.h*a.h*(a.h<0?1-E:1+E)+1.e-22);}
inline I rt(I a){return rv(sqrt(max(0.,a.l)),sqrt(max(0.,a.h)));}
inline I clamp(I x,I l=0,I h=1){return mn(h,mx(l,x));}
inline ostream& operator<<(ostream&o,I x){return o<<'['<<x.l<<','<<x.h<<']';}
const I G=.33*sq(I(.73))/cube(I(.55));
I g(I x){return G*cube(mx(0,x-.18));} I gp(I x){return 3*G*sq(mx(0,x-.18));}
I tau(I x){I v=clamp((x-.25820)/I(.12180));return v*(1+.35*(1-v));}
I R180(I y){
 I M=mn(1.33,y*(2-sq(I(.22))*(2*y-.407)));
 I m=1.33;
 if(y.l>=.78+E)m=1.325-.28*(lo(y)-.78);
 if(y.l>=.805+E)m=1.315-.49*(lo(y)-.805);
 if(y.l>=.84+E)m=1.291-.95*(lo(y)-.84);
 if(y.l>=.87+E)m=1.256-1.35*(lo(y)-.87);
 if(y.l>=.90+E)m=1.207-1.8*(lo(y)-.90);
 // above .935 R179; use relaxed constant endpoint
 if(y.h>=.93-E)m=mx(m,1.16);
 return hi(mn(M,m));
}
struct Rad{
 double l,h; I al,ah,aj,dl,dh,dj,pl,ph,is,v,nu,rhoN,l0,l1,k0,k1,n0,n1;
 bool read(){
  if(!(cin>>l>>h))return false;
  auto read=[](){long long a,b;cin>>a>>b;return rv(a/1.e9,b/1.e9);};
  for(auto p:{&al,&ah,&aj,&dl,&dh,&dj,&pl,&ph,&is,&v,&nu,&rhoN,&l0,&l1,&k0,&k1,&n0,&n1})*p=read();return true;
 }
};
struct Box{I t,x,a,z,b;};
vector<Rad> Rads;
thread_local long long leaves, checks, budget;
thread_local int maxlev;
bool debug=false;int xgrp,tgrp;
struct Geo{
 I t,x,a,z,b,w,u,S,n,M,iv,dv,TT,DD,TD,m,q0,q1,p0,p1,k,gm,hm,gt,vt,weight,ratio,Dt,Dt2,operatorQ;
 bool build(Box V){
  checks++;
  t=V.t;x=V.x;a=V.a;b=V.b;z=V.z;
  I y=clamp(a/b,.5,1);
  a.h=min(a.h,b.h);a.l=max(a.l,(.5*b).l);if(a.l>a.h)return false;
  M=I(1.302);
  if(y.l>=.840+E)M=hi(mn(M,1.291-.95*(lo(y)-.84)));
  if(y.l>=.870+E)M=hi(mn(M,1.256-1.35*(lo(y)-.87)));
  if(y.l>=.900+E)M=hi(mn(M,1.207-1.80*(lo(y)-.90)));
  z.h=min(z.h,(.93+.03*tau(hi(x))).h);z.h=min(z.h,rt(M).h);if(z.l>z.h)return false;
  w=1-sq(t);u=x-cube(t);
  n=I(floor(mn(46,M/sq(a)-1).h));
  M=hi(mn(M,(n+1)*sq(a)));z.h=min(z.h,rt(M).h);if(z.l>z.h)return false;
  S=(z-a*t)/a;
  if(u.h<=0||sq(w).l>(S*u).h||sq(S).l>(n*w).h)return false;
  // Shifted Cauchy discriminant, bound on every off-axis curvature
  I mp=hi((lo(S)+rt((n-1)*(n*hi(w)-sq(lo(S)))))/n);
  I Tm=mn(mp,rt(w));m=hi(Tm);
  // cubic upper via one spike
  I sh=lo(mx(0,(lo(S)-m)/(n-1)));
  I cub=(m+2*sh)*hi(w)-(2*m*sh+sq(sh))*lo(S)+m*sq(sh)*n;
  if(cub.h<u.l)return false;
  u.h=min(cub.h,u.h);x.h=min(x.h,(u+cube(t)).h);if(x.l>x.h||u.l>u.h)return false;
  // refine cubic cap m: y^3+(w-y^2)^2/(S-y)<=u, choose upper shift
  I sft=clamp((lo(w)-sq(m))/(hi(S)-m),0,.17);
  for(int j=0;j<3;j++){
   I h=sft;
   
   double probe=(m.mid()+.08);
   // Newton nomination for the shifted moment test
   double f=max(.0,lo(w).l-m.h*m.h);
   double den=S.h-m.h,dr=3*m.h*m.h-4*m.h*f/den+f*f/(den*den);
   if(dr>0)probe=m.h-(m.h*m.h*m.h+f*f/den-u.h)/dr+1.e-9;
   if(probe<.18)probe=.18;
   if(probe<m.l && sq(I(probe)).h<w.l && (I(probe)*hi(S)).l>w.l){
    I ck=cube(I(probe))+sq(lo(w)-sq(I(probe)))/(hi(S)-probe);
    if(ck.l>u.h)m=I(probe);else break;
   } else if(probe<m.l&&cube(I(probe)).l>u.h)m=I(probe);else break;
  }
  
  iv=a-z*t;dv=t*(t-x);
  TT=hi(M-sq(z)-sq(iv)/w);TD=a*w-(z-a*t)*u/w;
  if(TT.h<0||TD.l>E)return false;
  M=hi(M);
  TD.h=min(TD.h,0.);
  // optimize D and Q upper bounds by support moment positivity
  I h=0;if((m*lo(S)-hi(w)).l>0)h=clamp((m*hi(w)-hi(u))/(m*lo(S)-hi(w)),0,.17);
  DD=hi(m*hi(u)-2*h*(m*lo(w)-hi(u))+sq(h)*(m*hi(S)-lo(w))-sq(mx(lo(u),0))/hi(w));
  if(DD.h<0||sq(TD).l>(TT*DD).h)return false;
  TT=mx(0,TT);DD=mx(0,DD);
  TD.l=max(TD.l,-rt(TT*DD).h);
  if(tgrp<5){gt=g(t);vt=gp(t);}
  else {I C=tgrp==5?.33+.30*(t-.73):I(.36);gt=sq(t)*C;vt=2*t*C+(tgrp==5?.30:0)*sq(t);}
  ratio= t.l<.1 ? I(0,1.e-20) : gt/t;
  weight= t.l<.1?I(0,1.e-20):2*gt*sq(w)/sq(t)*(inv(S)+inv(t*n));
  if(m.h<=.18-E) weight=mx(weight,2*gt*sq(w)/(t*(t*S-w)));
  hm=hi(mx(.181,m));
  k=hm.h>.73?I(2):lo(3*hm/(hm-.18));
  gm=lo(hm/(hm-mn(.18,lo(t))));
  if(t.h>.18){
   I f=1-.18/hm,v=(1-.18/mx(t,.18))/f;
   I g0=.18/mx(t,.18)*(1+v+sq(v))/f;
   gm=lo(t.l<.18?mn(gm,g0):g0);
  }
  gm=mn(gm,5);k=mn(k,200);
  if(tgrp>=5||hm.h>.73)gm=I(0,0);
  I gh=g(hm);
  q1=hi(mn(mn(hi(u)*gh/sq(hm),(hi(u)-2*h*lo(w)+sq(h)*hi(S))*gh/sq(hm-h)),(hi(w)-2*h*lo(S)+n*sq(h))*hm*gh/sq(hm-h)));
  if(hm.h>.73)q1=hi(.36*hi(u));if(q1.h<0)return false;
  I hh=clamp((lo(S)-hm)/(n-1),0,.17),wh=gh/sq(hm-hh),wg=wh*(3/(hm-.18)-2/(hm-hh));
  I dgr=hm-wh/wg;
  I qr=(sq(TD)/mx(1.e-12,TT)+sq(u-w*hh)/w-dgr*(u-2*hh*w+sq(hh)*S))*wg;
  q0=hm.h>.73?I(0,0):lo(mx(I(0,0),qr));
  if(q0.l>q1.h)return false;
  p1=inv(hm+wh/wg);p0=(1-hm*p1)*wh*(hi(w)-2*hh*lo(S)+n*sq(hh));
  Dt=3*t*t;Dt2=2*w;
  operatorQ=hi(gh/hm);
  return true;
 }
};

struct Eval:Geo{
 I r,rz,eta,etp,kap,xf,Qsp,ff,fz,fu,dlo,kc,of,PAB,Fd,Vx;
 I A,H,L,C,E0,R,X,N,nu,mu,dp,fp,JJ;
 bool active;I u_beta;
 void setupg(){
  I T=tau(x),T0=clamp((x-.25820)/I(.12180)),h=.68+.03*T;
  I u=clamp((z-.25)/h),u1=1-u,delta=mx(0,h+.25-z);
  I a0=.18+.40*u+.3*sq(sq(u)),a1=.40+1.2*cube(u);
  I r0=sq(u)*(1+a0*u1);
  I ru=lo(u),rv0=hi(u);
  r=I(clamp(sq(ru)*(1+(.18+.40*ru+.3*sq(sq(ru)))*(1-ru))).l,clamp(sq(rv0)*(1+(.18+.40*rv0+.3*sq(sq(rv0)))*(1-rv0))).h);
  rz=(2*u*(1+a0*u1)+sq(u)*(a1*u1-a0))/h;
  I alt=(1.12+u1*(4.72+u1*(-17.64+u1*(25.6+u1*(-22.5+u1*(10.8-2.1*u1))))))/h;
  rz=I(max(alt.l,rz.l),min(alt.h,rz.h));
  eta=.2*r*(1-r)*(1-.4*r*sq(sq(r)));
  etp=.2*(1-2*r-.4*sq(sq(r))*r*(6-7*r));
  I d=1-r;
  alt=-.12+d*(-.56+d*(3.6+d*(-6.4+d*(6+d*(-2.88+.56*d)))));
  etp=I(max(alt.l,etp.l),min(alt.h,etp.h));
  bool tr=xgrp>=4&&xgrp<=7;
  kap=tr?.09*(1.35-.70*T0)/I(.12180):I(0,0);
  X=kap*u;u_beta=u;
  ff=-delta*(2.4-(1-T)*mx(0,.65-3*delta));
  fz=2.4+(1-T)*(delta.h<.65/3-E ?-.65+6*delta:delta.l>.65/3+E?I(0):I(min(0.,(-.65+6*delta).l),plus1(.65)));
  xf=fz+delta*mx(0,.65-3*delta)/.03;
  I ustar=rv(.258198889,.258198891);
  dlo=rv(-.055641,-.048384)-(.08*mn(x,ustar)+.035*clamp(x-ustar,0,.30-ustar));
  of=x.h<=ustar.l?I(.24):x.l>=.30?I(0):
            x.l>=ustar.h?(x.h<=.30?I(.105):rv(0,.105)):
            x.h<=.30?rv(.105,.24):rv(0,.24);
  kc=x.l<ustar.h?I(.006375):I(0);
  Vx=hi(sq(dv)/w+DD);
 }
 bool setup(const Rad&v,int side){
  I df=side==1?lo(dlo):side==2?hi(dlo):dlo;
  I la=b*t/(v.l>=5?I(.4678):mx(.4678,1-b*t*v.h));
  nu=v.nu;mu=v.rhoN;
  bool ac=xgrp==0&&v.l<1.32;
  I gain=v.aj+la*v.dj;
  I aL=v.al-la*v.dl-v.v*df-(ac?.011:0),aH=(v.ah-la*v.dh);
  I pL=v.pl+v.v*df-(ac?.004:0);
  I us=v.l>=1.18&&v.l<1.55?.027:0;
  A=lo(aH+r*(aL-aH)+(r*(1-r))*gain-z*us);
  H=lo(v.ph+r*(pL-v.ph)-eta*v.is-z*ff-.035-kc-nu*t*gt);
  I ls=rz*(v.l0+r*v.l1+la*(v.k0+r*v.k1)+v.v*df-etp*v.is+(ac?rv(-.022,.0005):I(0)));
  L=ls-us;
  N=hi(sq(rz)*(v.n0+la*v.n1));
  C=lo(fz-N-(ac?.009:0)*sq(rz));
  if(C.l<=0||(H-nu*q1).l<=0)return false;
  E0=of*r*v.v+X*ls;
  R=kap*(2*u_beta*N-xf);
  I om=hi(sq(X)*N+sq(R)/(4*C));
  dp=hi(w*Vx*om);fp=hi(Vx*om);
  I rho=mu/nu;
  JJ=lo(nu*(2*gm-sq(4*gm+rho)/(4*(k+2*gm))));
  return true;
 }
 bool verify(I Q){
  I h=lo(H-nu*Q),B=h+nu*ratio,F=lo(h+2*B-fp);
  I c=lo(A+2*w*B+nu*weight+JJ*Q);
  I d=lo(w*(h+w*nu*vt+2*sq(t)*B)+sq(t)*nu*weight-dp);
  if(c.l<=0||F.l<=0||d.l<=0)return false;
  I p=4*t*w*B-mu*w*gt+2*t*nu*weight;
  I r0=R/(2*C);
  double f=F.l,dd=d.l,l=L.mid(),ee=E0.mid(),r1=r0.mid(),ac=iv.mid(),dc=dv.mid(),tp=TT.l,td=TD.mid(),dt=DD.l,rc=ac+r1*dc;
  double shift=((p.mid()-l*ac+ee*dc)*rc/dd-(l*tp-ee*td+r1*(l*td-ee*dt))/f)/(rc*rc/dd+(tp+2*r1*td+r1*r1*dt)/f+1/C.l);
  I st=shift,lt=L+st,et=E0-st*r0;
  I cost0=sq(st)/C, cost1=sq(p-lt*iv+et*dv)/d,cost2=(sq(lt)*TT+sq(et)*DD-2*lt*et*TD)/F;
  I diff=4*c-cost0-cost1-cost2;
  if(debug)cerr<<" diff "<<diff<<" cost0 "<<cost0<<" cost1 "<<cost1<<" cost2 "<<cost2<<" AHF "<<A<<H<<F<<" B "<<B<<" C "<<C<<" L "<<L<<" J "<<JJ<<" nu "<<nu<<" E0 "<<E0<<" R "<<R<<" bits "<<c<<d<<p<<endl;
  return diff.l>0;
 }
};

thread_local long long rows;
int maxdepth=21;
thread_local int fn=-1;
bool ok(Box X,int depth,int last=-1){
 Eval G;
 if(!G.build(X))return true;
 bool split=false;G.setupg();
 auto run=[&](int i){
  rows++;
  if(G.setup(Rads[i],0)&&G.verify(G.q1)&&G.verify(G.q0))return true;
  if(X.t.width()>.02 || xgrp>4)return false;
  for(int side:{1,2})if(!(G.setup(Rads[i],side)&&G.verify(G.q1)&&G.verify(G.q0)))return false;return true;
 };
 if(!split){
  if(last>=0&&!run(last))split=true;
  if(!split)for(unsigned j=0;j<Rads.size();j++)
   if((int)j!=last&&!run(j)){split=true;last=j;break;}
 }
 if(!split){leaves++;maxlev=max(maxlev,depth);return true;}
 if(depth>=maxdepth||checks>=budget){
  cerr<<setprecision(8)<<"FAIL "<<depth<<" row "<<last<<" s "<<(last>=0?Rads[last].l:0)<<" after "<<checks<<" t "<<X.t<<" x "<<X.x<<" a "<<X.a<<" b "<<X.b<<" z "<<G.z<<" m "<<G.m<<" M "<<G.M<<" Q "<<G.q0<<G.q1<<" T2 "<<G.TT<<" D2 "<<G.DD<<endl;
  if(last>=0&&depth>=maxdepth&&!debug){debug=true;run(last);debug=false;}
  return false;
 }
 double q[]={X.t.width()*(X.t.l>.40?2.0:1.),X.x.width()*1.7,X.a.width()*1.1,G.z.width()*3.,X.b.width()*.55};
 int k=max_element(q,q+5)-q;
 X.z=G.z;
 Box Y=X;
 I *p[]={&X.t,&X.x,&X.a,&X.z,&X.b},*r[]={&Y.t,&Y.x,&Y.a,&Y.z,&Y.b};
 double mid=p[k]->mid();
 r[k]->l=p[k]->h=mid;
 return ok(Y,depth+1,last)&&ok(X,depth+1,last);
}
int main(int argc,char **argv){
 int jmin=argc>4?atoi(argv[4]):0, jmax=argc>5?atoi(argv[5]):20;
 int task=argc>1?atoi(argv[1]):-1;
 budget=argc>2?atoll(argv[2]):1000000;
 if(argc>3)maxdepth=atoi(argv[3]);
 Rad R;
 while(R.read())Rads.push_back(R);
 assert(Rads.size()>=68);
 stable_sort(Rads.begin(),Rads.end(),[](Rad a,Rad b){return abs(a.l-.96)<abs(b.l-.96);});
 double XX[]={.14,.25,.25819888,.25819890,.25820,.28,.30,.335,.38,.41,.45,.50,.65,.80,.98};
 double TT[]={.50,.55,.575,.62,.65,.73,.83,.97};
 for(int i=(int)size(XX)-2;i>=0;i--){
  xgrp=i;if(task>=0&&task!=i)continue;
  for(int j=(int)size(TT)-2;j>=0;j--){
   tgrp=j;if(j<jmin||j>jmax)continue;checks=leaves=rows=0;maxlev=0;
   bool ck=ok(Box{rv(TT[j],TT[j+1]),rv(XX[i],XX[i+1]),rv(.14,.25),rv(i<8?.745:.65,.96),rv(.25083,.25342)},0);
   cout<<(ck?"PASS":"FAIL")<<" "<<i<<" "<<j<<" "<<checks<<" "<<leaves<<" "<<rows<<" "<<maxlev<<" "<<clock()*.000001<<endl;
   if(!ck)return 1;
  }
 }
}
