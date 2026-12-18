// Audit restriction: R294 effective n28–48, R292 section1 gives a<=.22039. Only empty-box pruning changed.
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
struct Box{
 double l[5],u[5];
 A at(int i)const{return A(l[i],u[i],i);}
};
const A mu=.04675,G=A(.33)*sq(A(.73))/cb(A(.55));
int group; bool endpt; int arm;
A powt(A s,A q){A t=1;for(int j=15;j>=1;--j)t=1+(s-1)*(q-(j-1))/j*t;t.e+=3.e-14;return t;}
int piece,side,wedge;
int match(Box b){
 A t=b.at(0),R=b.at(1),x=b.at(2),e=b.at(3),s=b.at(4);
 A k;
 if(wedge){
  A m[]={.16*e,.18*(x-.25820),.017*(.38-x),.025*(.08-e),.031*(s-1),.014*(1.14-s)};
  k=m[wedge-1];
  if(k.hi()<0)return 0;
  for(int j=0;j<6;j++)if(j+1!=wedge&&(k-m[j]).lo()>0)return 0;

 }
 A p=1-sq(t)-sq(R),ex=x-cb(t)-cb(R);
 if((ex-.085*p).hi()<0)return 0;
 A h=ex/p,n1=45*sq(h)-p;
 if(h.hi()<.085||h.lo()>.39)return 0;
 if(x.lo()>(side?.3800000001:.3000000001)||x.hi()<(side?.2999999999:.2581999999)||n1.hi()<0)return 0;
 if(x.lo()<.20||x.hi()>.44||t.rad()>.03||R.rad()>.02||h.rad()>.017)return -1;
 A xi=(x-.25820)/A(.12180),T=xi*(1.35-.35*xi),z0=.93+.03*T,z=z0-e;
 if(z.hi()<.4666||h.lo()>R.hi())return 0;
 A Tp=(1.35-.70*xi)/A(.12180),J0=(p+h*(R+t))/z,ao=inv(J0),a=ao*h;
 if(a.lo()>A(.22039).hi()||a.hi()<.139999)return 0;
 A n2=1.302*sq(J0)-p-2*sq(h);
 if(n2.hi()<0)return 0;
 A n=n1.hi()<n2.hi()?n1:n2;

 A n3=(2/A(.25083)+A(.25083)*.36)*h*J0-p-4*sq(h);
 if(n3.hi()<0)return 0;
 if(n3.hi()<n.hi())n=n3; A n4=(1.2155-1.885*(a/.25342-.90))*sq(J0)-p-2*sq(h); if(n4.hi()<0)return 0; if(n4.hi()<n.hi())n=n4;
 A ah=h,ak=.09,ar=R,wm=n*sq(ao);
 bool cap=R.c<.35;
 bool small=ar.hi()<=.18; if(small)R=.18;else if(ar.lo()<.249)R=.29;
 A S=ar+p/ah, ss=1-sq(t), nh=x-cb(t)-2*ak*ss+sq(ak)*S;
 A N=n*R*sq(ak/ah)+sq(ar-ak)*(R-ar)+(p/sq(ah))*sq(ah-ak)*(R-ah);
 A be=1-e/(z0-.25),ramp=.18+.40*be+.30*sq(sq(be));
 A r=sq(be)*(1+ramp*(1-be)),rm=1-r;
 A rz=(2*be*(1+ramp*(1-be))+sq(be)*((1-be)*(.40+1.20*cb(be))-ramp))/(z0-.25);
 A eta=.20*r*rm*(1-.4*sq(sq(r))*r);
 A etarp=.20*((1-2*r)*(1-.4*sq(sq(r))*r)-2*sq(sq(r))*r*rm);
 A X=.09*Tp*be;
 A Fz=2.4+(1-T)*(-.65+6*e),Fx=-.09*Tp*Fz-3*Tp*e*(.65-3*e);
 A F=-e*(2.4-(1-T)*(.65-3*e));
 if(arm==2){F=-2.4*e;Fz=2.4;Fx=-.09*Tp*Fz;}
 A q=sq(s),kp=piece>0&&piece<4?A(1):A();
 A sh=powt(s,-.70),sp=powt(s,.18);
 A dhs=-.623*sh/s, c1p=A(.0549)/1.82, c2p=1.06*sq(A(.623))/1.58,c3p=(sq(A(.57))-sq(A(.22)))/1.82;
 A p0=c1p+kp*c3p+((.2079-c1p+c2p-kp*c3p*powt(1.015,1.82))*sp-c2p*sq(sh))/q;

 A hl=dhs,hL=.89*sh,hH=1.28-.35*s*(1-.125*s),hd=(hL-hH)/s,hh=-.35*(1-.25*s),fd=-.45-.12/s+.35*kp*(1-1.015/s);
 A ph=.4489+.1225*(1-.125*s),pl=p0;
 A AL=.0065+1.06*sq(hl)+sq(.22+.35*kp)-.82*p0,AH=.4489+.1225*(1-.25*s);
 A nu,nr;A nhs=piece<2?A(.8):piece==2?A(.44):A(.025)/.07;
 nu=(piece<2?A(.984):piece==2?A(1.032):A(1.054))+nhs*(s-(piece<2?A(1):piece==2?A(1.06):A(1.11)));nr=nhs*s;

 A P=.50,c=.059*(1.14-s)/.14-P*e;
 A cs=-A(.059)/.14,cx=-.03*Tp*P;
 if(piece==4){
   hl=-.155-.47*s;hd=.195-.27875*s;fd=-.45-.12/s;
   pl=.128-.024*s+.1039*sq(s);AL=.128-.048*s+.3117*sq(s);
   nu=.984-1.35*(1-s);nr=1.35*s;
   P=.30+.20*sq(sq(sq(s)));c=.053+.10*(s-.94)-P*e;
   cs=.10-1.6*sq(cb(s))*s*e;cx=-.03*Tp*P;
 }
 if(arm>=3){
  if(piece==4){ r=1;rz=0;rm=0;eta=0;X=0;F=0;Fz=0;Fx=0;c=.053+.10*(s-.94);cs=.10;cx=0;P=0;
 A gk=.90,rk=.23;
 if(arm==3){ if((-gk*e-rk*(1-s)).lo()>0)return 0; c=c+gk*e;P=-gk;cx=.03*gk*Tp; }
 else{if((-gk*e-rk*(1-s)).hi()<0)return 0; c=c-rk*(1-s);cs=cs+rk;}
}
  else{r=1;rz=0;rm=0;eta=0;X=0;F=0;Fz=0;Fx=0;c=.059*(1.14-s)/.14;cs=-A(.059)/.14;cx=0;P=0;}
 }
 else if(arm){if(c.lo()>0)return 0; cs=0;cx=0;c=0;P=0;}else if(c.hi()<0)return 0;
 A Y=R-.18,kt,gt,gpt,gg;
 if(group==0)gg=R/(R-t);
 else{A rr=small?A(1):1-.18/R,rati=(t-.18)/(t*rr);kt=G*cb(t-.18);gt=kt/t;gpt=3*G*sq(t-.18);gg=(.18/t)*(1+rati+sq(rati))/rr;}
 A Q=R*G*cb(Y),Qp=nh*G*cb(Y)/sq(R-ak)-Q,theta=2*(1-sq(t))/(1+2*sq(t)),kj=nu*theta,Gn=nu*G;
 A kr=.115; bool tang=group&&t.lo()>.44; if(tang&&!small){ A u=1-.18/R,v=1-.18/t,o=kr/.18,j=1-o;gg=.18/t*(sq(o*v)/u+2*o*j*v*(v+u)/sq(u)+sq(j)*(sq(v)+u*v+sq(u))/cb(u))/sq(1-kr/t);}
 A Dr=Gn*sq(Y)*(3+2*gg*Y/R),Br=G*sq(Y)*(nr*Y/2-3*nu*R);
 A Cr=G*R*sq(Y)*(3*nu*R-nr*Y);
 A df=(side?A(0):.035*(.30-x))+(endpt?-.07050-.05267*(.25083-a):-.077761+.05267*(a-.12671));
 A bs=A(.25082999999,.25342000001,5)*s;
 A dt=inv(1-bs*t),delta=q-1+bs*x,zz=z*x-a;
 A hs=hh+r*(hl-hh),fl=.67+(-.45+.35*kp)*r;
 A dl=piece==4?df:df/q, da=piece==4?df:-dl;
 A A0=r*(AL+da)+rm*AH-sq(fl)-dt*sq(hs)+bs*zz*(2*c+s*cs);
 if(piece==4)A0=A0-eta;
 A es=piece==4?A(1):1/s;
 A H=r*(pl+dl)+rm*ph-eta*es-z*F-.006-c*((q-1)*z+a*bs)-nu*(t*kt+Q+Qp);
 A L0=rz*(pl+dl-ph-etarp*es-2*(fl*fd+dt*hs*hd));
 A nn=sq(rz)*(sq(fd)+dt*sq(hd));
 A L=L0+2*c*(q+bs*x)+s*delta*cs+bs*zz*P;
 A C=Fz-nn+delta*P;
 A E=(side?A(0):.105*r*sq(es))+X*L0-3*bs*(c*z+cx*zz)+2*mu*t;
 A J=2*X*nn+Fx+3*(bs*c+delta*cx);
 A Dx=-sq(X)*nn;
 if(wedge){
  A hs0=hs,h1=rz*hd,h2=-X*h1,ht=hH+s*r*hd,D=1-bs*x;
  A ks,k1,k2;
  if(wedge==1){k1=-.16/s;k2=-.09*Tp*k1;}
  if(wedge==2)k2=.54/s;
  if(wedge==3)k2=-.051/s;
  if(wedge==4){k1=.025/s;k2=-.09*Tp*k1;}
  if(wedge==5)ks=.031;
  if(wedge==6)ks=-.014;
  A W=(2*ht-k)*k/(q*D),l1=2*k/(s*D),l2=2*(ht-k)/(s*D);
  H=H+W;
  A0=A0+l1*hs0+l2*ks+W*(-1+bs*x/D)+dt*ks*(2*hs0-ks);
  L=L+l1*h1+l2*k1+2*dt*(hs0*k1+h1*ks-ks*k1);
  E=E-l1*h2-l2*k2-W*(3*bs/D)-2*dt*(hs0*k2+h2*ks-ks*k2);
  C=C+dt*k1*(2*h1-k1);
  J=J+2*dt*(h1*k2+h2*k1-k1*k2);
  Dx=Dx+dt*k2*(2*h2-k2);
 }
 A D0=3*H-mu*sq(t)+2*nu*gt;
 A D1=4*mu*t+(group?2*nu*gt/t:A());
 A D2=group?2*nu*gt/sq(t):A(); if(tang){A ww=kr/(t-kr);D1=D1-2*nu*gt/t*sq(ww);D2=2*nu*gt/sq(t-kr);}
 A Dh=D0+D1*h+D2*sq(h),DR=D0+D1*R+D2*sq(R)+Dr;
 A Ds=H+mu*sq(t)+nu*gpt;
 A fvp=.5*(1+C), fvm=.5*(1-C); if(arm>=3)C=1; if(C.lo()<=0||D0.lo()<=0||Ds.lo()<=0||Dh.lo()<=0||DR.lo()<=0)return -2;
 A om=arm>=3?C:sq(J)/(4*C)-Dx;
 A Bs=nr*kt/2-nu*t*gpt,Cs=nu*sq(t)*gpt-nr*t*kt;
 A Ap=A0-H-mu*(1+2*t*(x-t));
 double m11=0,m12=0,m22=C.c,dd0=1,dd1=0,ee0=0,ee1=0;
 auto row=[&](double y,double k,double dd,double B){
  double ell=a.c-z.c*y,d=y*(y-x.c),b1=B+.5*(L.c*ell-E.c*d),b2=-om.c*(fvm.c*ell-.5*J.c*d),
    j1=-y,j2=C.c*(fvp.c*ell+.5*J.c*d);
  if(arm<3){b2=-om.c*d;j2=C.c*ell+.5*J.c*d;} double sc=k/dd;m11+=j1*j1*sc;m12+=j1*j2*sc;m22+=j2*j2*sc;
  dd0-=j1*b1*sc;dd1-=j2*b1*sc;ee0-=j1*b2*sc;ee1-=j2*b2*sc;
 };
 row(t.c,1,Ds.c,Bs.c);row(h.c,p.c/(h.c*h.c),Dh.c,0);double rr=ar.c-.18,br=G.c*rr*rr*(nr.c*rr/2-3*nu.c*ar.c),dd=D0.c+D1.c*ar.c+D2.c*ar.c*ar.c+(rr>0?Gn.c*rr*rr*(3+2*gg.c*rr/ar.c):0); row(ar.c,1,dd,rr>0?br:0);row(0,max(0.,n.c/(h.c*h.c)),D0.c,0);
 double det=m11*m22-m12*m12;
 if(!(det>1e-9))return -4;
 V qd={(dd0*m22-dd1*m12)/det,(ee0*m22-ee1*m12)/det};
 V pd={(dd1*m11-dd0*m12)/det,(ee1*m11-ee0*m12)/det};
 V el={.5*L+fvp*pd.a,fvp*pd.b-fvm},de={-.5*E+.5*J*pd.a,.5*J*(pd.b+1)};
 if(arm<3){el={.5*L+C*pd.a,C*pd.b};de={-.5*E+.5*J*pd.a,.5*J*pd.b-om};}
 V c0=el*a,c1=-(A(1))*(qd+el*z+de*x),c2=de;
 V phh=el*ao+c1+c2*h,pr=c0+R*(c1+c2*R)+V{Br,0},pt=c0+t*(c1+c2*t)+V{Bs,0};
 M M0=M{Ap+Cs+Cr+2*qd.a,qd.b,om}-sq(pd)*C-sq(pt)/Ds-sq(pr)/DR;
 M Sh=sq(phh)/Dh;
 M MA=M0-Sh*p-sq(el)*(wm/D0);
 if(debug)cerr<<"x "<<x.c<<" a "<<a.c<<" MA "<<MA.a.c<<" "<<MA.a.rad()<<" "<<MA.b.c<<" "<<MA.c.c<<"\n";
  {
    V va=phh*(h/Dh);
    V pg=c0+ar*(c1+c2*ar); A Dg=D0+ar*(D1+ar*D2),Dline=D0+ar*D1;
    if(Dline.lo()<=0||Dg.lo()<=0)return -5;
    V qg=c1+(ar+h)*c2-(D1+(ar+h)*D2)*va;
    M AG=M{Ap+Cs+2*qd.a,qd.b,om}-sq(pd)*C-sq(pt)/Ds
        -Sh*p-sq(el)*(wm/D0)-sq(pg)/Dg-aa(sq(nr)*G*sq(sq(Y))*nh/(12*nu*R*sq(R-ak)))
        -sq(qg)*(sq(ar-h)*D2*sq(ar)/(Dline*Dg));
    if(psd(AG))return 100;
 }
 h=ak;
 V py=c0+h*(c1+h*c2),hy=py/(D0+D1*h+D2*sq(h));
 M slope=pair2(hy,c1+2*h*c2)-(D1+2*h*D2)*sq(hy);
 V q1=c1+c2*h-(D1+D2*h)*hy,q2=c2-D2*hy; M ub=sq(q1)/D0,u0=ub+pair2(hy,c2)-D2*sq(hy);
 M u1=((sq(pr)/DR+aa(kj*Q-Cr)-sq(py)/(D0+D1*h+D2*sq(h))-slope*(R-h))/sq(R-h)-u0)/R;
 M U1=ub*D1+u1*D0-pair2(q2,q1),U2=ub*D2+D1*u1-sq(q2),U3=D2*u1;
 MA=M{Ap+Cs+kj*(Q+Qp)+2*qd.a,qd.b,om}-sq(pd)*C-sq(pt)/Ds
  -sq(el)*((wm+sq(a)+p*sq(ao))/D0)-slope*S-u0*(ss-2*ak*S)-u1*nh;
 if(!psd(MA))return 1;
 M Lc0=MA*(D0*R),Lc1=.18*(MA*(D1*R-D0)+N*U1),Lc2=sq(A(.18))*(MA*(D2*R-D1)+N*U2); if(!psd(3*Lc0+Lc1)||!psd(3*Lc0+2*Lc1+Lc2))return 2;
 if(small)return 100;
 if(!psd(MA*((D0+.18*D1+.0324*D2)*Y)+(U1+.18*U2+.0324*U3)*(N*.18)))return 3;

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
 M qs[7];
 A yj=1;
 const int a6[]={1,6,15,20,15,6,1};
 for(int j=0;j<=6;j++){
   qs[j]=yj*(MA*hmult[j]+N*div[j])/A(a6[j]);yj=yj*Y;
 }
 for(int j=1;j<=6;j++)for(int k=6;k>=j;k--)qs[k]=qs[k]+qs[k-1];
 for(int j=1;j<=6;j++)if(!psd(qs[j]))return 4+j;
 return 100;
}
int total,leaves,skips,peak,limit=400000,rcs[24];double scale[5]={1.35,2.5,3.,4,1.};
bool rec(Box b,int k=0){
 ++total;peak=max(k,peak);int ret;
 try{endpt=false;ret=match(b);if(ret==100){endpt=true;ret=match(b);}}catch(Bad&){ret=-3;}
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
 int choice=atoi(argv[1]); group=choice%10;arm=(choice/10)%10;piece=(choice/100)%10; wedge=(choice/1000)%10;side=choice/10000;Box b;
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
