#include <bits/stdc++.h>
using namespace std;
// For C++20 on a standard IEEE binary64 machine, no fast math, FMA contraction off.
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);
inline double plus1(double x){return x+(abs(x)+1e-22)*3.4e-16;}
inline double minus1(double x){return x-(abs(x)+1e-22)*3.4e-16;}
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
I tau(I x){I v=clamp((x-.25)/.13);return v*(1+.35*(1-v));}
I R180(I y){
 I M=mn(1.33,y*(2-sq(I(.22))*(2*y-.333)));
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
struct Box{I t,x,a,z,b,s;};
int k0,si;

I pwr(I w,int n){I out=1;for(;n;n>>=1,w=sq(w))if(n&1)out=out*w;return out;}
I fracpow(I q,I h){
 I cut=q,c=1,y=1;for(int j=1;j<=9;++j){c=c*(j-1-h)/j;y=y+c*cut;cut=cut*q;}
 return y+rv(-3.e-9,3.e-9);
}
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
  M=hi(mn(54*sq(a),R180(y)));
  M=hi(mn(M,1.314));
  if (y.h<.71-E || y.l>.785+E)M=hi(mn(M,1.310));
  if (y.l>.805+E) M=hi(mn(M,1.302));
  z=.93+.03*I(tau(lo(x)).l,tau(hi(x)).h)-z;z.l=max(z.l,I(.745).l);z.h=min(z.h,rt(M).h);if(z.l>z.h)return false;
  w=1-sq(t);u=x-cube(t);
  a.l=max(a.l,(lo(z)/(t+rt(53*w))).l);
  if(u.h<=0)return false;
  a.h=min(a.h,(hi(z)*hi(u)/(lo(t)*hi(u)+sq(lo(w)))).h);
  if(a.l>a.h)return false;
  M=hi(mn(M,54*sq(a)));
  n=hi(mn(53,M/sq(a)-1));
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

  for(int j=0;j<3;j++){

   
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
  // Offslots bounded by x^{1/3}<.725.
  m=mn(.725,m);hm=mx(.1800001,m);
  q1=(m.h<.18-E)?I(0,0):hi(mn(mn(hi(u)*g(hm)/sq(hm),(hi(u)-2*h*lo(w)+sq(h)*hi(S))*g(hm)/sq(hm-h)),(hi(w)-2*h*lo(S)+n*sq(h))*hm*g(hm)/sq(hm-h)));
  if(q1.h<0)return false;
  I L=lo(t),H=hi(t),wl=1-sq(L),wh=1-sq(H),hu=hi(S);
  gt=hi(g(t)); ratio=hi(t*gt+q1);
  auto Iw=[&](I c,I f){return sq(f)*g(c)/c;};
  I yl=Iw(L,wl),yh=Iw(H,wh);

  weight=lo(2*(mn(yl/L,yh/H)/hu+mn(yl/sq(L),yh/sq(H))/n));
  if(m.h<=.18-E&&(t*S-w).l>0)weight=mx(weight,lo(2*mn(yl,yh)/(t*hu-wh)));
  vt=lo(2*mn(yl,yh)+weight);
  auto dww=[](I c,I f){return f*(3-c*(4*c-.18))*G*sq(c-.18);};
  Dt=lo(mn(dww(L,wl),dww(H,wh)));
  Dt2=lo(mn((2-3*sq(L))*g(L)/L,(2-3*sq(H))*g(H)/H));
  k=I((wl*g(L)).l,(wh*g(H)).h);
  return true;
 }
};


struct Wedge{I e,es,ex,ez;};
struct Eval:Geo{
 I bhref,H,A,L,C,E0,R,X0,JJ,nu,mu,S1,s,Fz,Fx,Delta,bs,bt,dt,v,etarp,eta,sl,dlo,V,z0,tp,kap,be,r,rz,om,h0,hs,hz,amp,amp0,pp,dp;
 I A0,H0,L0,N;
 bool left;
 Wedge W[8];int nw;
 void setup(Box V0){
  b=V0.b;s=V0.s;left=s.mid()<1;bs=b*s;bt=bs*t;dt=inv(1-bt);
  I I0=clamp((x-.25)/.13),T=I(tau(lo(x)).l,tau(hi(x)).h);tp=(1.35-.70*I0)/.13;
  z0=.93+.03*T;Delta=V0.z;
  I u1=Delta/(z0-.25);be=clamp(1-u1);kap=.09*tp;X0=kap*be;
  auto base=[](I u){return sq(u)*(1+(.18+.40*u+.30*sq(sq(u)))*(1-u));};
  r=I(base(lo(be)).l,base(hi(be)).h);
  rz=(1.12+u1*(4.72+u1*(-17.64+u1*(25.6+u1*(-22.5+u1*(10.8-2.1*u1))))))/(z0-.25);
  I rm=1-r;
  eta=.20*r*rm*(1-.4*pwr(r,5));
  etarp=-.12+rm*(-.56+rm*(3.6+rm*(-6.4+rm*(6-2.88*rm))));
  Fz=2.4+(1-T)*(-.65+6*Delta);Fx=-kap*Fz-3*tp*Delta*(.65-3*Delta);
  I ff=-Delta*(2.4-(1-T)*(.65-3*Delta));
  I pl,plp,fl,fh=.67,fd,hl,hh=-.35*(1-.25*s),hd;
  sl=left?I(1):inv(s);v=sq(sl);
  I hH=1.28-.35*s*(1-.125*s);
  if(left){
   fl=.22;fd=-.45-.12/s;
   hl=-.155-.47*s;hd=.195-.27875*s;
   pl=.128+s*(-.024+.1039*s);
   plp=.128-sq(I(.155))-sq(I(.22))+s*(-.048-.94*I(.155)+.0908*s);
   nu=.984-1.35*(1-s);mu=1.35*s;
  }else{
   I q=1-sl,om=fracpow(q,.70);
   hl=-.623*om*sl;auto hd0=[](I s){return (.89*fracpow(1-inv(s),.70)-1.28)/s+.35*(1-.125*s);};hd=I(hd0(hi(s)).l,hd0(lo(s)).h);
   fl=s.mid()<1.015?.22:.57;fd=s.mid()<1.015?-.45-.12*sl:-.10-.47525*sl;
   I cp=1.06*sq(I(.623))/1.58,pp=(sq(fl)+.0065)/1.82;
   I bb=.2079+cp-pp-(sq(fl)-sq(I(.22)))*rv(.0274677,.0274678)/1.82;
   auto pl0=[&](I m){return pp+bb*fracpow(1-m,1.82)-cp*sq(m*fracpow(1-m,.70));};pl=I(pl0(hi(sl)).l,pl0(lo(sl)).h);
   plp=.0065-.82*pl+.06*sq(hl);
   if(s.mid()<1.06){nu=.984+.80*(s-1);mu=.80*s;}
   else if(s.mid()<1.11){nu=1.032+.44*(s-1.06);mu=.44*s;}
   else{nu=1.054+I(.025)*(s-1.11)/.07;mu=I(.025)*s/.07;}
  }
  h0=hH+r*s*hd;hs=hh+r*(hl-hh);hz=rz*hd;
  I ph=sq(fh)+.35*I(.35)*(1-.125*s);
  I AL=plp-bt*dt*sq(hl),AH=(.35*I(.35))*(1-.25*s)*s*(.25-b*t)*dt;
  A0=r*AL+rm*AH+r*rm*(sq(fl-fh)+dt*sq(hl-hh))-(left?eta:I(0));
  H0=r*pl+rm*ph-eta*sl-z*ff-.035;
  L0=rz*(pl-ph-etarp*sl-2*((fh+r*(fl-fh))*fd+dt*hs*hd));
  N=sq(rz)*(sq(fd)+dt*sq(hd));
  dlo=I((-.0550-.48*(b-.22)-.061*(b-a)).l,(-.05384-.450*(b-.22)-.047*(b-a)).h)+.035*mx(0,.30-x);
  amp0=.018+.50*clamp(x-.23,0,.07)+.10*((left?s:I(1))-.94);
  V=left?I(1):(1.14-s)/.14;
  pp=.30+.20*(left?pwr(s,8):I(1));dp=left?1.60*pwr(s,7):I(0);
  amp=amp0*V-pp*Delta;
  nw=0;
  if(left&&s.mid()<.98||s.mid()>1.10||Delta.mid()>.12) W[nw++]={0,0,0,0};
  else{
   Wedge a[]={{.085*Delta,0,.085*I(.03)*tp,-.085},{.09*(x-.25),0,.09,0},{ .017*(.38-x),0,-.017,0},{.014*(.12-Delta),0,-.014*I(.03)*tp,.014},{.020*(1.10-s),-.020,0,0},{.034*(s-.98),.034,0,0}};
   I e=a[0].e;for(auto g:a)e=mn(e,g.e);
   for(auto g:a)if(g.e.l<=e.h) {g.e=mx(0,e);W[nw++]=g;}
  }
 }
 void setJet(Wedge g,int dc,int side){
  I df=side==0?dlo:side==1?lo(dlo):hi(dlo);
  A=A0+r*v*(left?df:-df);H=H0+r*v*df;
  L=L0+rz*v*df;C=Fz-N;
  E0=(x.mid()<.30?.105:0)*r*v+X0*L;R=2*X0*N+Fx;JJ=-sq(X0)*N;
  if(dc==1){
    I c=mx(0,amp),cs=(left?I(.10):-amp0/.14)-dp*Delta,cx=(x.mid()<.30?.5*V:I(0))-.03*tp*pp,cz=pp;
    I q=sq(s),del=q-1+bs*x,fix=mx(0,z*x-a);
    A=A+bs*fix*(2*c+s*cs);H=H-c*((q-1)*z+a*b*s);
    L=L+2*c*(q+bs*x)+s*del*cs+bs*fix*cz;C=C+del*cz;
    E0=E0-3*bs*(c*z+cx*fix);R=R+3*(bs*c+del*cx);
  }
  if(g.e.h>1.e-15 || abs(g.es).h+abs(g.ex).h+abs(g.ez).h>1.e-15){
    I e=g.e,es=g.es,el=g.ez/s,ed=3*g.ex/s;
    I den=s*(1-bhref*x),cost=(2*h0-e)*e/den;
    I mu=2*((h0-e)/den+dt*hs),zi=2*e/den;
    A=A+es*(mu-dt*es)+hs*zi-cost*(1-2*bhref*x)/den;
    H=H+cost/s;mu=mu-2*dt*es;
    I cf=zi+2*dt*es;
    L=L+el*mu+hz*cf;
    E0=E0-ed*mu+X0*hz*cf-cost*3*bhref/den;
    C=C+dt*el*(2*hz-el);
    R=R+2*dt*(hz*(ed-X0*el)-el*ed);
    JJ=JJ-dt*ed*(2*X0*hz+ed);
  }
 }

 bool verify(){
   I h=lo(H-nu*q1);
   if((H-nu*ratio).l<=0||C.l<=0)return false;
   I T=lo(2*w*h+nu*vt),K=lo(w*h+nu*Dt),J=mu*k;
   I F=lo(3*h+nu*Dt2);
   I AA=A+T, BB=2*t*T-J;
   I D=K+sq(t)*T;
   I r=R/(2*C),O=hi(mx(0,-JJ+R*r/2));
   I D1=D-O*sq(dv);
   I F1=lo(D1*F-O*hi(D)*DD);
   if(F1.l<=0||D1.l<=0||F.l<=0)return false;
   double il=iv.mid(),jd=dv.mid(),r0=r.mid(),o=O.mid(),ol=o*jd/D1.mid(),ft=F.mid(),d1=D1.mid(),cc=C.mid(),cd=O.mid()*D.h/F1.mid(),tt=TT.l,td=TD.mid(),dd=DD.l;
   double u0=(BB.mid()+E0.mid()*jd-L.mid()*il),u1=il+r0*jd,e0=-E0.mid()-ol*u0,e1=r0+ol*u1;
   double v0=L.mid()*td+e0*dd,v1=td+e1*dd;
   double m0=-u0*u1/d1+(L.mid()*(tt+e1*td)+e0*v1+cd*v0*v1)/ft;
   double m1=1/cc+u1*u1/d1+(tt+2*e1*td+e1*e1*dd+cd*v1*v1)/ft;
   I shift=-m0/m1, lt=L+shift, et=shift*r-E0;
   I rgt=BB-lt*iv-et*dv,xi=rgt.mid()/(2*d1), uE=et-O*dv*rgt/D1;
   I en=sq(lt)*TT+sq(uE)*DD+2*lt*uE*TD;
   I dx=lt*TD+uE*I(0.,DD.h);
   I stay=4*(A+T*sq(1-t*xi)+(K-O*sq(dv))*sq(xi)+(J+lt*iv+et*dv)*xi)-sq(shift)/C;
   I dshift=sq(2*t*T-J-lt*iv-et*dv-2*(D-O*sq(dv))*xi)/D1;
   I diff=stay-dshift-(mx(0,en)+sq(dx)*hi(D)*O/F1)/F;
   if(debug)cerr<<"diff "<<diff<<" Q "<<q1<<" H "<<h<<" D "<<D1<<" FF "<<F1<<" F "<<F<<" shift "<<shift<<" lt "<<lt<<" et "<<et<<" A "<<A<<" B "<<BB<<" L "<<L<<" E "<<E0<<" C "<<C<<" R "<<R<<" JJ "<<JJ<<" AA "<<AA<<" stay "<<stay<<" dshift "<<dshift<<" TD "<<TD<<" T2 "<<TT<<" D2 "<<DD<<endl;
   return diff.l>0;
 }
 bool match(){
  for(int i=0;i<nw;i++)for(int j=0;j<=1;j++){
   if((j==1&&amp.h<0)||(j==0&&amp.l>0))continue;
   setJet(W[i],j,0);if(verify())continue;
   if(t.width()>.018)return false;
   setJet(W[i],j,1);if(!verify())return false;
   setJet(W[i],j,2);if(!verify())return false;
  }
  return true;
 }
};
long long maxn=500000;
int maxd=50;
double cut[]={.94,.98,1,1.015,1.06,1.10,1.11,1.14};
bool rec(Box v,int depth=0){
 Eval e;if(!e.build(v))return true;e.bhref=v.b*v.s;
 auto test=[&](I q){Box u=v;u.b=q;e.setup(u);return e.match();};
 if(test(hi(v.b))&&test(lo(v.b))){leaves++;maxlev=max(maxlev,depth);return true;}
 if(depth>maxd||checks>maxn){
  cerr<<setprecision(9)<<"Failure "<<depth<<" n "<<checks<<" s "<<v.s<<" x "<<v.x<<" z "<<v.z<<" t "<<v.t<<" a "<<v.a<<" b "<<v.b<<" m "<<e.m<<" M "<<e.M<<" TT "<<e.TT<<" Q "<<e.q0<<"-"<<e.q1<<" D "<<e.dlo<<" nw "<<e.nw<<" amp "<<e.amp<<endl;
  if(depth>=maxd){debug=true;e.match();debug=false;}
  return false;
 }
 v.x=e.x;v.a=e.a;
 double w[]={v.t.width()*1.4,v.x.width()*1.1,v.a.width()*.80,v.z.width()*3.5,0.,v.s.width()*(si==1?3.:2.2)};
 int k=max_element(w,w+6)-w;
 Box u=v;
 I *l[]={&v.t,&v.x,&v.a,&v.z,&v.b,&v.s},*r[]={&u.t,&u.x,&u.a,&u.z,&u.b,&u.s};
 l[k]->h=r[k]->l=l[k]->mid();
 return rec(v,depth+1)&&rec(u,depth+1);
}
int main(){
 double xx[]={.25,.26,.28,.30,.34,.36,.38};
 double tt[]={.50,.54,.575,.62,.65,.68,.725};
 double dd[]={0,.004,.012,.030,.060,.12,.215};
 maxn=2000000;maxd=65;
 for(si=0;si<7;si++)for(tgrp=0;tgrp+1<size(tt);tgrp++){
   checks=leaves=0;maxlev=0;
   for(xgrp=0;xgrp+1<size(xx);xgrp++)for(int ig=0;ig+1<size(dd);ig++)
    if(!rec({rv(tt[tgrp],tt[tgrp+1]),rv(xx[xgrp],xx[xgrp+1]),rv(.1338,.24568),rv(dd[ig],dd[ig+1]),rv(.22,.24568),rv(cut[si],cut[si+1])}))return 1;
   cout<<"PASS "<<si<<" "<<tgrp<<" "<<checks<<" "<<leaves<<" "<<maxlev<<endl;
 }
}