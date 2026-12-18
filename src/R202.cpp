#include <bits/stdc++.h>
using namespace std;
static_assert(numeric_limits<double>::is_iec559);
struct Bad{};
struct A{
 double c,e,l[6];
 A(double v=0):c(v),e(1e-15*abs(v)+1.e-27),l{}{}
 A(double x,double y,int i):A((x+y)*.5){l[i]=(y-x)*.5;e+=3e-15*(abs(x)+abs(y));}
 double lin()const{return abs(l[0])+abs(l[1])+abs(l[2])+abs(l[3])+abs(l[4])+abs(l[5]);}
 double rad()const{return lin()+e;}
 double lo()const{return c-rad()-1e-14*(abs(c)+rad()+1.e-25);}
 double hi()const{return c+rad()+1e-14*(abs(c)+rad()+1.e-25);}
};
inline A operator+(const A&x,const A&y){
 A z;z.c=x.c+y.c;for(int i=0;i<6;i++)z.l[i]=x.l[i]+y.l[i];
 z.e=(x.e+y.e+1e-15*(abs(z.c)+z.lin())+1.e-27)*1.000000000000005;
 return z;}
inline A operator-(A x){x.c=-x.c;for(auto&v:x.l)v=-v;return x;}
inline A operator-(const A&x,const A&y){return x+(-y);}
inline A operator*(const A&x,const A&y){
 A z;z.c=x.c*y.c;for(int i=0;i<6;i++)z.l[i]=x.c*y.l[i]+y.c*x.l[i];
 double xx=x.lin(),yy=y.lin();
 z.e=((x.e+1e-15*xx)*abs(y.c)+(y.e+1e-15*yy)*abs(x.c)+(xx+x.e)*(yy+y.e)+1.e-15*abs(z.c)+1.e-27)*1.00000000000001;
 return z;}
inline A inv(const A&x){
 double t=x.rad()/abs(x.c);if(!(t<=.90))throw Bad{};A z;z.c=1/x.c;
 for(int i=0;i<6;i++)z.l[i]=-z.c*z.c*x.l[i];
 z.e=((x.e+x.rad()*t/(1-t))*abs(z.c)+2e-15)*abs(z.c)*1.0000000000001+1.e-27;return z;}
inline A operator/(const A&x,const A&y){return x*inv(y);}
inline A sq(const A&x){return x*x;}
inline A cb(const A&x){return x*x*x;}
struct V{A a,b;};
inline V operator+(V x,V y){return {x.a+y.a,x.b+y.b};}
inline V operator-(V x,V y){return {x.a-y.a,x.b-y.b};}
inline V operator*(A q,V x){return {x.a*q,x.b*q};}
inline V operator*(V x,A q){return q*x;}
inline V operator/(V x,A q){return inv(q)*x;}
struct M{A a,b,c;};
inline M operator+(M x,M y){return {x.a+y.a,x.b+y.b,x.c+y.c};}
inline M operator-(M x,M y){return {x.a-y.a,x.b-y.b,x.c-y.c};}
inline M operator-(M x){return {-x.a,-x.b,-x.c};}
inline M operator*(A q,M x){return {q*x.a,q*x.b,q*x.c};}
inline M operator*(M x,A q){return q*x;}
inline M operator/(M x,A q){return inv(q)*x;}
inline M sq(V x){return {sq(x.a),x.a*x.b,sq(x.b)};}
inline M pair2(V x,V y){return {2*x.a*y.a,x.a*y.b+x.b*y.a,2*x.b*y.b};}
inline M aa(A x){return {x,A(),A()};}
bool debug=false;
inline bool psd(M X){
 if(!(X.c.lo()>0))return false;
 A y=X.b.c/X.c.c;
 A f=X.a-y*(2*X.b-y*X.c),z=X.b-y*X.c;
 double v=max(z.hi(),-z.lo());
 return f.lo()*X.c.lo()>1.00000000000001*v*v+1.e-25;
}
bool p6(M*q,int depth=2){
 bool ok=true; for(int i=0;i<=6;i++)if(!psd(q[i])) {ok=false;break;} if(ok)return true;
 if(!depth)return false;
 M a[7],l[7],r[7];for(int i=0;i<=6;i++)a[i]=q[i];l[0]=q[0];r[6]=q[6];
 for(int j=1;j<=6;j++){
  for(int i=0;i<=6-j;i++)a[i]=.5*(a[i]+a[i+1]);
  l[j]=a[0];r[6-j]=a[6-j];
 }
 return p6(l,depth-1)&&p6(r,depth-1);
}
struct Box{
 double l[5],u[5];
 A at(int i)const{return A(l[i],u[i],i);}
};
const A mu=.04675,G=A(.33)*sq(A(.73))/cb(A(.55));
int group; bool endpt; int piece,arm; bool active;int zone;
A powt(A s,A q){A t=1,v=(s-1.75)/A(1.75);for(int j=30;j>=1;--j)t=1+v*(q-(j-1))/j*t;t.e+=1.e-13;return t*(q.c>0?A(1.1059789184343471):A(.6758858679716275));}
int match(Box b,bool alt=false){
 A t=b.at(0),R=b.at(1),k0=b.at(2),e=b.at(3),s=b.at(4);
 A p=1-sq(t)-sq(R),h=p*k0/(1-k0*(t+R)),n1=45*sq(h)-p;
 A x=cb(t)+cb(R)+h*p;
 if(x.hi()<.2999999999||x.lo()>.3800000001||x.lo()>k0.hi()+1.)return 0;
 if(zone==2&&x.lo()>.315000001)return 0;
 if(zone==3&&(x.hi()<.314999999||x.lo()>.365000001))return 0;
 if(zone==4&&x.hi()<.364999999)return 0;
 if(h.hi()<.084999||h.lo()>.410001)return 0;
 bool left=true,pure=arm>=5;
 if(x.lo()>.3800000001||x.hi()<.2581999999||n1.hi()<0)return 0;
 if(t.rad()>.04||R.rad()>.025||h.rad()>.023)return -1;
 A xi=(x-.25820)/A(.12180),T=xi*(1.35-.35*xi),Tp=(1.35-.7*xi)/A(.12180),z0=.93+.03*T,z=z0-e;

 if(z.lo()>1.14106||z.hi()<.3684||h.lo()>R.hi())return 0;
 A a=k0*z,J0=h/a,ao=z*(1-k0*(t+R))/p;
 if(a.lo()>.24992||a.hi()<.139999)return 0;
 A maxM=a.hi()<=.69*.2508299?1.284:a.hi()<=.71*.2508299?1.294:a.hi()<=.73*.2508299?1.299:1.302;A n2=maxM*sq(J0)-p-2*sq(h);
 if(n2.hi()<0)return 0;
 A nI=n2; double maxn=floor((maxM/sq(a)).hi()+1e-7); if(maxn<=46)n2=A(maxn-2)*sq(h)-p; if(n2.hi()<0)return 0;
 A n=n1.hi()<n2.hi()?n1:n2;

 A n3=(2/A(.25083)+A(.25083)*.36)*h*J0-p-4*sq(h);
 if(n3.hi()<0)return 0;
 if(n3.hi()<n.hi())n=n3; A n4=(1.2155-1.885*(a/.25342-.90))*sq(J0)-p-2*sq(h); if(n4.hi()<0)return 0; if(n4.hi()<n.hi())n=n4;
 A ah=h,ak=.09,ar=R,wm=n*sq(ao);
 bool cap=R.c<.35;
 bool small=ar.hi()<=.18; if(small)R=.18;else if(ar.lo()<.19)R=.241;
 A S=ar+p/ah, ss=1-sq(t), nh=x-cb(t)-2*ak*ss+sq(ak)*S;
 A N=n*R*sq(ak/ah)+sq(ar-ak)*(R-ar)+(p/sq(ah))*sq(ah-ak)*(R-ah);
 A be=pure?A(1):1-e/(z0-.25),ramp=.18+.40*be+.30*sq(sq(be));
 A r=sq(be)*(1+ramp*(1-be)),rm=1-r;
 A rz=(2*be*(1+ramp*(1-be))+sq(be)*((1-be)*(.40+1.20*cb(be))-ramp))/(z0-.25);
 A eta=.20*r*rm*(1-.4*sq(sq(r))*r);
 A etarp=.20*((1-2*r)*(1-.4*sq(sq(r))*r)-2*sq(sq(r))*r*rm);
 A X=.09*Tp*be;
 A Fz=2.4+(1-T)*(-.65+6*e),Fx=-.09*Tp*Fz-3*Tp*e*(.65-3*e);
 A F=-e*(2.4-(1-T)*(.65-3*e));
 if(arm==4){F=-2.4*e;Fz=2.4;Fx=-.09*Tp*Fz;}
 if(pure){r=1;rm=0;rz=0;eta=0;F=0;Fz=0;Fx=0;X=0;}
 A P=.30+.20*sq(sq(sq(s))),c=.053,cs;
 if(!pure){
   c=c-P*e;cs=-1.6*sq(cb(s))*s*e;
   if(arm>=3){if(c.lo()>0)return 0; cs=0;c=0;P=0;}else if(c.hi()<0)return 0;
 }else if(arm==5){ c=c+.90*e;P=-.90;}
 else{ c=c-.0138;P=0;}
 A nu=piece<4?.74*s:.984-1.35*(1-s),nr=piece<4?nu:1.35*s;
 A Y=R-.18,kt,gt,gpt,gg;
 if(group==0)gg=small?A(1):R/(R-t);
 else{A rr=small?A(1):1-.18/R,rati=(t-.18)/(t*rr);kt=G*cb(t-.18);gt=kt/t;gpt=3*G*sq(t-.18);gg=(.18/t)*(1+rati+sq(rati))/rr;}
 A Q=R*G*cb(Y),Qp=nh*G*cb(Y)/sq(R-ak)-Q,theta=2*(1-sq(t))/(1+2*sq(t)),kj=nu*theta,Gn=nu*G;
 A kr=.115; bool tang=group&&t.lo()>.44; if(tang&&!small){ A u=1-.18/R,v=1-.18/t,o=kr/.18,j=1-o;gg=.18/t*(sq(o*v)/u+2*o*j*v*(v+u)/sq(u)+sq(j)*(sq(v)+u*v+sq(u))/cb(u))/sq(1-kr/t);}
 A Dr=Gn*sq(Y)*(3+2*gg*Y/R),Br=G*sq(Y)*(nr*Y/2-3*nu*R);
 A Cr=G*R*sq(Y)*(3*nu*R-nr*Y);
 A b0=A(.25082999999,.25342000001,5),bs=b0*s,q=sq(s),dt=inv(1-bs*t),delta=q-1+bs*x,zz=z*x-a;
 A ddx=zone?A():A(.035);
 A df=(endpt?-.07050-.05267*(.25083-a):-.077761+.05517*(a-.12671))+ddx*(.30-x);
 A invs=piece?inv(s):A(1);
 auto interp=[&](int val[],int ki[],int k)->pair<A,A>{
    A slope=A(val[k+1]-val[k])*1000/(ki[k+1]-ki[k]);
    A th=A(val[k])-slope*ki[k]/1000; 
    return {(slope+th*invs)/100000,slope/100000};};
 int ks[]={0,200,330,500,600,700,730,760,800,840,870,900,940};
 int ux0[]={0,1000,1000,1000,645,530,532,487,321,149,30,9,0};
 int vx0[]={0,531,509,616,407,346,408,404,274,111,3,-2,0};
 int kw[]={0,330,700,760,840,900,940},bw[]={0,100,-230,-90,-6,0,0};
 int idx=piece-(piece>=6)-(piece>=9), ix=idx<2?0:idx<5?1:idx<7?2:idx<9?3:idx<11?4:5;
 auto [us,upd]=interp(ux0,ks,idx);auto [vs,vpd]=interp(vx0,ks,idx);auto [os,opd]=interp(bw,kw,ix);
 A hh=1.28-.35*s*(1-.125*s),hhp=-.35*(1-.25*s);
 A ph=.4489+.1225*(1-.125*s),ahh=.4489+.1225*(1-.25*s);
 A hl=1.28-.155*s-.235*q-us*s,hs=-.155-.47*s-upd,jL=-.155-.468*s,jp=-.468;
 A fs=piece<5?.22-A(.12)/.70:A(.22),fd=piece<5?fs-.67:-.45-.12*invs;
 A pl=.128-.024*s+.1039*q+df+os+vs,al=.128-.048*s+.3117*q+df+opd+vpd;
 A htot=hh+r*(hl-hh),htots=hhp+r*(hs-hhp),hzs=rz*(.195-.27875*s-us),htotz=s*hzs;
 A fs0=.67+r*(fs-.67),fzs=rz*fd;

 A prx=piece<6?A(1):piece<13?(3.6*invs-4):A(),pps=piece<6?A(1):piece<13?A(-4):A();
 A Z0=z0-.25,alpha=be-.94-.05*T, Xb,Xz,Yb,Yz,Yt;
 if(arm==0||arm==1){
    A v=e/(.16*Z0);
    if(v.lo()>1)return 0;
    Xb=.22/Z0*e*sq(sq(1-v));Xz=-.22/Z0*cb(1-v)*(1-5*v);
 }else if(!pure&&be.lo()>.84)return 0;
 if(arm==0||pure){
    if(alpha.hi()<0)return 0;
    Yb=.10*T*alpha;Yz=pure?A():.10*T/Z0;Yt=.10*(alpha-.05*T);
 }else if(alpha.lo()>0)return 0;
 A XX=Yb-(1-sq(T))*Xb, XZZ=Yz-(1-sq(T))*Xz,XXT=Yt+2*T*Xb;
 A A0=al+rm*(ahh-al)-eta-sq(fs0)-dt*sq(htots)+bs*zz*(2*c+s*cs)+pps*XX;
 A H=pl+rm*(ph-pl)-eta-z*F-.006-c*((q-1)*z+a*bs)-nu*(t*kt+Q+Qp)+prx*XX;
 A L0=rz*(pl-ph-etarp)-2*(fs0*fzs+dt*htots*hzs)+prx*XZZ;
 A L=L0+2*c*(q+bs*x)+s*delta*cs+bs*zz*P;
 A nrad=sq(fzs)+dt*sq(hzs);
 A C=Fz-nrad+delta*P,cx=-.03*Tp*P;
 A E=3*ddx*r+X*L0-3*Tp*prx*XXT-3*bs*(c*z+zz*cx)+2*mu*t;
 A J=2*X*nrad+Fx+3*(bs*c+delta*cx),loss=sq(X)*nrad,j0=0,DX=1;
 if((piece==12||piece==13)&&zone>=2){A dP=A(.0024),pm=piece==12?dP*(s-.892):dP*.2*(.94-s),pm1=piece==12?dP:-.2*dP;
 A xi=zone==2?(x-.30)/A(.015):zone==4?(.38-x)/A(.015):A(1),dxi=zone==2?inv(A(.015)):zone==4?-inv(A(.015)):A();
 H=H+pm*xi/s; A0=A0+pm1*xi; E=E-3*dxi*pm/s; }
 A D0=3*H-mu*sq(t)+2*nu*gt-6*j0*t;
 A D1=4*mu*t+(group?2*nu*gt/t:A())-12*j0;
 A D2=group?2*nu*gt/sq(t):A(); if(tang){A ww=kr/(t-kr);D1=D1-2*nu*gt/t*sq(ww);D2=2*nu*gt/sq(t-kr);}
 A Dh=D0+D1*h+D2*sq(h),DR=D0+D1*R+D2*sq(R)+Dr;
 A Ds=H+mu*sq(t)+nu*gpt-6*j0*t;
 if((D0+D1*R).lo()<=0)return -2;
 A fvp=.5*(1+C), fvm=.5*(1-C); if(pure) C=1; if(C.lo()<=0||D0.lo()<=0||Ds.lo()<=0||Dh.lo()<=0||DR.lo()<=0)return -2;
 A om=pure?C:loss+sq(J)/(4*C);
 A Bs=nr*kt/2-nu*t*gpt,Cs=nu*sq(t)*gpt-nr*t*kt;
 A Ap=A0-H-mu*(1+2*t*(x-t));
 double m11=0,m12=0,m22=C.c,m13=0,m23=0,m33=1/DX.c,dd2=0,ee2=0,dd0=1,dd1=0,ee0=0,ee1=0;
 auto row=[&](double y,double k,double dd,double B){
  double ell=a.c-z.c*y,d=y*(y-x.c),b1=B+.5*(L.c*ell-E.c*d),b2=-om.c*(fvm.c*ell-.5*J.c*d),
    j1=-y,j2=C.c*(fvp.c*ell+.5*J.c*d);
  if(!pure){b2=-om.c*d;j2=C.c*ell+.5*J.c*d;} double sc=k/dd;m11+=j1*j1*sc;m12+=j1*j2*sc;m22+=j2*j2*sc;
  m13+=j1*d*sc;m23+=j2*d*sc;m33+=d*d*sc;dd2-=d*b1*sc;ee2-=d*b2*sc;dd0-=j1*b1*sc;dd1-=j2*b1*sc;ee0-=j1*b2*sc;ee1-=j2*b2*sc;
 };
 row(t.c,1,Ds.c,Bs.c);row(h.c,p.c/(h.c*h.c),Dh.c,0);double rr=ar.c-.18,br=G.c*rr*rr*(nr.c*rr/2-3*nu.c*ar.c),dd=D0.c+D1.c*ar.c+D2.c*ar.c*ar.c+(rr>0?Gn.c*rr*rr*(3+2*gg.c*rr/ar.c):0); row(ar.c,1,dd,rr>0?br:0);row(0,max(0.,n.c/(h.c*h.c)),D0.c,0);
 if(active){
    m11-=m13*m13/m33;m12-=m13*m23/m33;m22-=m23*m23/m33;
    dd0-=m13*dd2/m33;dd1-=m23*dd2/m33;ee0-=m13*ee2/m33;ee1-=m23*ee2/m33;
 }
 double det=m11*m22-m12*m12;
 if(!(det>1e-9))return -4;
 V qd={(dd0*m22-dd1*m12)/det,(ee0*m22-ee1*m12)/det};
 V pd={(dd1*m11-dd0*m12)/det,(ee1*m11-ee0*m12)/det};
 V rd=active?V{(dd2-qd.a.c*m13-pd.a.c*m23)/m33,(ee2-qd.b.c*m13-pd.b.c*m23)/m33}:V{};
 V el={.5*L+fvp*pd.a,fvp*pd.b-fvm},de={-.5*E+.5*J*pd.a,.5*J*(pd.b+1)};
 if(!pure){el={.5*L+C*pd.a,C*pd.b};de={-.5*E+.5*J*pd.a,.5*J*pd.b-om};}
 V c0=el*a,c1=-(A(1))*(qd+el*z+de*x),c2=de;
 V phh=el*ao+c1+c2*h,pr=c0+R*(c1+c2*R)+V{Br,0},pt=c0+t*(c1+c2*t)+V{Bs,0};
 M M0=M{Ap+Cs+Cr+2*qd.a,qd.b,om}-sq(pd)*C-sq(rd)/DX-sq(pt)/Ds-sq(pr)/DR;
 M Sh=sq(phh)/Dh;
 M MA=M0-Sh*p-sq(el)*(wm/D0);
 if(debug)cerr<<"x "<<x.c<<" a "<<a.c<<" MA "<<MA.a.c<<" "<<MA.a.rad()<<" "<<MA.b.c<<" "<<MA.c.c<<"\n";
 {
    V va=phh*(h/Dh);
    V pg=c0+ar*(c1+c2*ar); A Dg=D0+ar*(D1+ar*D2),Dline=D0+ar*D1;
    if(Dline.lo()<=0||Dg.lo()<=0)return -5;
    V qg=c1+(ar+h)*c2-(D1+(ar+h)*D2)*va;
    M AG=M{Ap+Cs+2*qd.a,qd.b,om}-sq(pd)*C-sq(rd)/DX-sq(pt)/Ds
        -Sh*p-sq(el)*(wm/D0)-sq(pg)/Dg-aa((piece<4?nu:sq(nr)/nu)*G*sq(sq(Y))*nh/(12*R*sq(R-ak)))
        -sq(qg)*(sq(ar-h)*D2*sq(ar)/(Dline*Dg));
    if(psd(AG))return 100;
 }
 h=ak;
 V py=c0+h*(c1+h*c2),hy=py/(D0+D1*h+D2*sq(h));
 M slope=pair2(hy,c1+2*h*c2)-(D1+2*h*D2)*sq(hy);
 V q1=c1+c2*h-(D1+D2*h)*hy,q2=c2-D2*hy; M ub=sq(q1)/D0,u0=ub+pair2(hy,c2)-D2*sq(hy);
 M u1=((sq(pr)/DR+aa(kj*Q-Cr)-sq(py)/(D0+D1*h+D2*sq(h))-slope*(R-h))/sq(R-h)-u0)/R;
 M U1=ub*D1+u1*D0-pair2(q2,q1),U2=ub*D2+D1*u1-sq(q2),U3=D2*u1;
 MA=M{Ap+Cs+kj*(Q+Qp)+2*qd.a,qd.b,om}-sq(pd)*C-sq(rd)/DX-sq(pt)/Ds
  -sq(el)*((wm+sq(a)+p*sq(ao))/D0)-slope*S-u0*(ss-2*ak*S)-u1*nh;
 if(!psd(MA))return 1;
 M Lc0=MA*(D0*R),Lc1=.18*(MA*(D1*R-D0)+N*U1),Lc2=sq(A(.18))*(MA*(D2*R-D1)+N*U2); if(!alt){
 if(!psd(3*Lc0+Lc1)||!psd(3*Lc0+2*Lc1+Lc2))return 2;
 if(small)return 100;
 if(!psd(MA*((D0+.18*D1+.0324*D2)*Y)+(U1+.18*U2+.0324*U3)*(N*.18)))return 3;
 }else{
   M a0=MA*D0+nh*U1,a1=.18*(MA*D1+nh*U2),a2=.0324*(MA*D2+nh*U3);
   if(!psd(a0)||!psd(2*a0+a1)||!psd(a0+a1+a2))return 2;
   if(small)return 100;
 }

 A zt=.18-h;
 M Ip[5]={sq(py)/(D0+D1*h+D2*sq(h))+zt*slope+sq(zt)*(u0+.18*u1),slope+2*zt*(u0+.18*u1)+sq(zt)*u1,
          u0+(.18+2*zt)*u1,u1,{}};
 A ce=3*nu-nr-kj;
 Ip[2].a=Ip[2].a+G*sq(A(.18))*3*nu;
 Ip[3].a=Ip[3].a+G*.18*(3*nu+ce);
 Ip[4].a=G*ce;
 A DH[4]={.18*(D0+.18*D1+.0324*D2),D0+.36*D1+.0972*D2,D1+.54*Gn+.54*D2,D2+Gn*(3+2*gg)};
 V Pv[4]={c0+.18*(c1+.18*c2),c1+.36*c2,c2+V{-.54*Gn,0},V{G*(nr/2-3*nu),0}};
 M Hn[8]{};
 for(int j=3;j<8;j++)for(int k=max(0,j-4);k<=min(3,j);k++)Hn[j]=Hn[j]+Ip[j-k]*DH[k];
 for(int j=0;j<4;j++)for(int k=0;k<=j;k++){
   M yy=j==k?sq(Pv[k]):pair2(Pv[j],Pv[k]);
   if(k+j>=3)Hn[k+j]=Hn[k+j]-.18*yy;
   if(k+j>=2)Hn[k+j+1]=Hn[k+j+1]-yy;
 }
 M div[7];
 M l0=U1+.18*U2+.0324*U3;
 div[0]=l0*(sq(A(.18)*zt)/Y);
 div[1]=(div[0]+2*(.18*zt)*(.18+zt)*l0+sq(A(.18)*zt)*(U2+.36*U3))/Y;
 for(int j=6;j>=2;--j)div[j]=(j==6?-Hn[j+1]:Y*div[j+1]-Hn[j+1]);
 A hmult[7]{};
 for(int j=0;j<4;j++){
   hmult[j]=hmult[j]+sq(zt)*DH[j];hmult[j+1]=hmult[j+1]+2*zt*DH[j];hmult[j+2]=hmult[j+2]+DH[j];
 }
 if(alt){
  M V0[8]{};const int a7[]={1,7,21,35,35,21,7,1};A yj=1;
  for(int k=0;k<=6;k++){V0[k]=V0[k]+MA*(.18*hmult[k])+nh*Y*div[k];V0[k+1]=V0[k+1]+MA*hmult[k]-nh*div[k];}
  for(int k=0;k<8;k++){V0[k]=V0[k]*yj/A(a7[k]);yj=yj*Y;}
  for(int i=1;i<=7;i++)for(int k=7;k>=i;k--)V0[k]=V0[k]+V0[k-1];
  for(int k=0;k<=7;k++)if(!psd(V0[k]))return 12;
  return 100;
 }
 M qs[7];
 A yj=1;
 const int a6[]={1,6,15,20,15,6,1};
 for(int j=0;j<=6;j++){
   qs[j]=yj*(MA*hmult[j]+N*div[j])/A(a6[j]);yj=yj*Y;
 }
 for(int j=1;j<=6;j++)for(int k=6;k>=j;k--)qs[k]=qs[k]+qs[k-1];
 for(int j=1;j<=6;j++)if(!psd(qs[j]))return p6(qs)?100:4+j;
 return 100;
}
int total,leaves,skips,peak,limit=400000,rcs[24];double scale[5]={1.35,2.5,3.,4,1.5};
bool rec(Box b,int k=0){
 ++total;peak=max(k,peak);int ret;
 try{endpt=false;ret=match(b);if((ret>4&&ret!=100)&&k>=15)ret=match(b,true);if(ret==100){endpt=true;ret=match(b);if((ret>4&&ret!=100)&&k>=15)ret=match(b,true);}}catch(Bad&){ret=-3;}
 if(ret==100){leaves++;return true;} if(!ret){++skips;return true;}
 ++rcs[ret+8];
 if(k>68||total>limit){
   cerr<<setprecision(11)<<"stop "<<ret<<" at "<<k;
   for(int i=0;i<5;i++)cerr<<" ["<<b.l[i]<<","<<b.u[i]<<"]";cerr<<"\n";
   debug=true;try{match(b);}catch(Bad&){}return false;
 }
 int j=0;double m=-1;
 for(int i=0;i<5;i++){
   double u=(b.u[i]-b.l[i])*scale[i];if(u>m){m=u;j=i;}
 }
 Box c=b;
 c.l[j]=b.u[j]=.5*(b.l[j]+b.u[j]);
 return rec(b,k+1)&&rec(c,k+1);
}
int main(int argc,char**argv){
 assert(argc>=12);
 int j0=atoi(argv[1]);group=j0%10;arm=(j0/10)%10;piece=(j0/100)%100;zone=j0/10000;active=false;Box b;
 for(int i=0;i<5;i++){
  b.l[i]=atof(argv[2+2*i])-1e-12;b.u[i]=atof(argv[3+2*i])+1e-12;
 }
 if(argc>12)limit=atoi(argv[12]);
 if(argc>17)for(int i=0;i<5;i++)scale[i]=atof(argv[13+i]);
 bool pass=rec(b);
 cout<<pass<<" "<<total<<" "<<leaves<<" "<<skips<<" "<<peak;
 for(int i=0;i<24;i++)if(rcs[i])cout<<" "<<i-8<<":"<<rcs[i];
 cout<<" "<<(double)clock()/CLOCKS_PER_SEC<<endl;
 return !pass;
}
