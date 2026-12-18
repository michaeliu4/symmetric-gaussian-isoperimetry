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
I tau(I x){I v=clamp((x-.25)/.13);return v*(1+.35*(1-v));}
I R180(I y){
 I M=mn(1.33,y*(2-sq(I(.22))*(3-y-.407)));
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
 double l,h; I p,y,dh,v,nu,rhoN,dc1[4],dc2[4],s1,s2;
 bool read(){
  if(!(cin>>l>>h))return false;
  auto read=[](){long long a,b;cin>>a>>b;return rv(a/1.e9,b/1.e9);};
  p=read();y=read();dh=read();v=read();nu=read();rhoN=read();
  for(auto&v:dc1)v=read();for(auto&v:dc2)v=read();
  s1=read();s2=read();return true;
 }
};
struct Box{I t,x,a,z,b;};
vector<Rad> Rads;
thread_local long long leaves, checks, budget;
thread_local int maxlev;
bool debug=false;int xgrp;
struct Geo{
 I t,x,a,z,b,w,u,S,n,M,iv,dv,TT,DD,TD,m,q0,q1,p0,p1,k,gm,hm,gt,vt,weight,ratio,Dt,Dt2,operatorQ;
 bool build(Box V){
  checks++;
  t=V.t;x=V.x;a=V.a;b=V.b;z=V.z;
  I y=clamp(a/b,.5,1);
  a.h=min(a.h,b.h);a.l=max(a.l,(.5*b).l);if(a.l>a.h)return false;
  M=R180(y);
  z.l=max(z.l,(.93+.03*tau(lo(x))).l);z.h=min(z.h,rt(M).h);if(z.l>z.h)return false;
  w=1-sq(t);u=x-cube(t);
  n=hi(M/sq(a)-1);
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
  if(m.h>.72+E)return true; // force split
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
  gt=g(t);
  vt=gp(t);
  ratio= t.l<.1 ? I(0,1.e-20) : gt/t;
  weight= t.l<.1?I(0,1.e-20):2*gt*sq(w)/sq(t)*(inv(S)+inv(t*n));
  hm=hi(mx(.181,m));
  k=lo(3*hm/(hm-.18));
  gm=lo(hm/(hm-mn(.18,lo(t))));
  if(t.h>.18){
   I f=1-.18/hm,v=(1-.18/mx(t,.18))/f;
   I g0=.18/mx(t,.18)*(1+v+sq(v))/f;
   gm=lo(t.l<.18?mn(gm,g0):g0);
  }
  gm=mn(gm,5);k=mn(k,200);
  I gh=g(hm);
  q1=hi(mn(mn(hi(u)*gh/sq(hm),(hi(u)-2*h*lo(w)+sq(h)*hi(S))*gh/sq(hm-h)),(hi(w)-2*h*lo(S)+n*sq(h))*hm*gh/sq(hm-h)));
  if(q1.h<0)return false;
  I hh=clamp((lo(S)-hm)/(n-1),0,.17),wh=gh/sq(hm-hh),wg=wh*(3/(hm-.18)-2/(hm-hh));
  I dgr=hm-wh/wg;
  I qr=(sq(TD)/mx(1.e-12,TT)+sq(u-w*hh)/w-dgr*(u-2*hh*w+sq(hh)*S))*wg;
  q0=lo(mx(I(0,0),qr));
  if(q0.l>q1.h)return false;
  p1=inv(hm+wh/wg);p0=(1-hm*p1)*wh*(hi(w)-2*hh*lo(S)+n*sq(hh));
  Dt=3*t*t;Dt2=2*w;
  operatorQ=hi(gh/hm);
  return true;
 }
};


struct Eval:Geo{
 I k1,gm1,acost;
 I A,H,L,Ea,N,R,an,nu,mu,fp,dp,Neg0,N0,E1,tdm,eta0,cg;
 bool setup(const Rad&r){
  k1=k;gm1=gm;acost=I(0,0);
  bool left=r.l<1;
  nu=r.nu;mu=r.rhoN;an=r.v;
  I sx=clamp((x-.23)/.07),cd=xgrp>=3&&xgrp<=6?.5:0;
  I h[4];
  for(int j=0;j<4;j++)h[j]=sx.mid()<.5?r.dc1[j]+sx*(r.dc2[j]-r.dc1[j]):r.dc2[j]+(1-sx)*(r.dc1[j]-r.dc2[j]);
  I Dlow=-.05324+.20*(.25-b)+.045*(a-.5*b);
  I Dhigh=-.03230-.16*(b-.22);
  I Df=I(Dlow.l,Dhigh.h)-(.08*mn(x,.25)+.035*clamp(x-.25,0,.05));
  I offsetx=xgrp<=4?.24:xgrp<=6?.105:0;
  I ac=0,hc=0,kc=0;
  if(xgrp<=4){
    I mp=mx(t,hm);
    kc=hi(clamp(.38*(6*mp-3*x)*mn(.007465,.25-x),0,.008));
    I hc0=mx(.30,(.30+t)/2);
    if(t.h<=.48+E&&nu.l>=.70&&hm.l>=hc0.h+.02){
     I ui=hi(.38*clamp(.25-x,0,.007465));
     kc=hi(ui*(6*hc0-3*x));
     acost=hi(6*ui*mx(0,t-hc0)*sq(w));
     k1=k-.13;gm1=gm-.065;
    }
    const double p1[][2]={{0,0},{.00185,.0011},{.0025,.0024},{.005,.0032},{.0075,.0036},{.011,.004},{.011,.004}};
    const double p2[][2]={{0,0},{.00170,.00105},{.0024,.00235},{.0039,.00315},{.0042,.0035},{.0058,.00392},{.0059,.00392}};
    int ix=r.l<.77||r.l>=1.32?0:r.l<.87?1:r.l<.94?2:r.l<.966?3:r.l<.985?4:left?5:6;
    ac=t.h<.42?p2[ix][0]:p1[ix][0];hc=t.h<.42?p2[ix][1]:p1[ix][1];
    if(ix>=3&&ix<=5)ac=mn(ac,.0072);
  }
  I phi=r.l<.72?I(1):r.l>=.90?I(0):clamp(4*(.90/I(r.l-E,r.h+E)-1));
  I phip=r.l<.72?1:r.l>=.90?0:-4;
  I T=tau(x),Y=.10*T*(.06-.05*T);
  I Yp=xgrp>=5&&xgrp<=9?.10*(.06-.10*T)*(1.35-.70*((x-.25)/.13))/.13:0;
  I tcost=r.dh*t*b/(r.l>=5?I(.4834):mx(.4834,1-b*t*r.h));
  assert(nu.l>=.14 || r.l==0);
  I zxa=mx(0,z*x-a);
  A=lo(r.p-tcost-ac+an*(left?Df:-Df)+phip*Y+b*zxa*(2*h[1]+h[2])-(r.l>=1.18&&r.l<1.55?.027*z:0));
  H=lo(r.y+an*Df-.035-kc-hc+phi*Y+z*h[0]-a*b*h[1]-nu*t*gt);
  L=h[3]+b*x*(2*h[1]+h[2])-(r.l>=1.18&&r.l<1.55?.027:0);
  Ea=an*offsetx-3*Yp*phi-3*b*(h[1]*z+cd*r.s1*zxa);
  R=3*(b*h[1]+cd*(r.s2+b*x*r.s1));
  I mix=abs(iv)*rt(DD)+abs(dv)*rt(TT);
  I charge=mx(R,0);
  dp=hi(charge*(abs(iv*dv)+.4*mix));
  fp=hi(charge*(rt(TT*DD)+1.25*mix));
  if(R.l<0){
   I alt=.5*mx(0,rt((TT+sq(iv)/w)*(DD+sq(dv)/w))+a-z*x)*(-lo(R));
   dp=mx(dp,hi(w*alt));fp=mx(fp,hi(alt));
  }
  N0=hi(sq(L)*TT+sq(Ea)*DD-2*L*Ea*TD);
  return (H-nu*q1).l>0 && (H-nu*q1+kc-(xgrp<=4?.008:0.)).l>0;
 }
 struct Block{
  I F,A,B,D,V,Q;
 };
 Block coeff(I Q){
  I h=lo(H-nu*Q),B=h+nu*ratio,F=lo(h+2*B-fp);
  I c=A+2*w*B+nu*weight;
  I d=lo(w*(h+w*nu*vt+2*sq(t)*B)+sq(t)*nu*weight-dp-acost);
  I p=4*t*w*B-mu*w*gt+2*t*nu*weight-L*iv+Ea*dv;
  I P=hi(p0+p1*Q);
  I GT=I((a*Q/hm-(z-a*t)*Q/w).l,min(0.,(a*P-(z-a*t)*Q/w).h));
  I GD=I(P.h>0?max(0.,(sq(Q)/P-u*Q/w).l):0.,max(0.,(hm*Q-u*Q/w).h));
  return {F,lo(c),p,d,hi(L*GT-Ea*GD),Q};
 }
 bool verify(Block U,Block V,I l){
  I rho=nu.l>1.e-12?mu/nu:I(0,1.826);
  if(nu.l<0&&l.l!=0)return false;
  I J=lo(mx(0,nu)*(2*gm1-sq(4*gm1+rho-l)/(4*(k1+2*gm1))));
  I lam=l*nu;
  I a1=lo(U.A+J*U.Q-sq(U.B+lam*t*U.Q)/(4*U.D));
  I a2=lo(V.A+J*V.Q-sq(V.B+lam*t*V.Q)/(4*V.D));
  if(l.h>0){
   I q=hi((3*V.Q+U.Q)/4);
   if(q.l<=0||p0.l<0)return false;
   I beta=q/(p0+p1*q);
   bool up=(a*(p0+p1*q)-(z-a*t)*q/w).h<0, dn=(q/(p0+p1*q)-u/w).l>0;
   auto bound_v=[&](I Q){
    I P=p0+p1*Q;
    // max over L,E vertices at fixed parameters; affine in Q at each vertex.
    I lowT=a*Q/hm-(z-a*t)*Q/w;
    I highT=up?a*P-(z-a*t)*Q/w:0;
    I lowD=dn?(2*beta*Q-sq(beta)*P-u*Q/w):0;
    I highD=(hm-u/w)*Q;
    return hi(mx(0,L)*highT + mn(0,L)*lowT - mx(0,Ea)*lowD - mn(0,Ea)*highD);
   };
   U.V=bound_v(U.Q);V.V=bound_v(V.Q);
  }
  I nk=4*U.F*a1-N0-2*lam*U.V-sq(lam)*(operatorQ*U.Q-sq(U.Q)/w);
  I nl=4*V.F*a2-N0-2*lam*V.V-sq(lam)*(operatorQ*V.Q-sq(V.Q)/w);
  I nm=2*(U.F*a2+V.F*a1)-N0-lam*(V.V+U.V)-sq(lam)*(operatorQ*(V.Q+U.Q)/2-V.Q*U.Q/w);
  if(debug)cerr<<"lambda="<<l<<" diff="<<nk<<nl<<nm<<" at "<<U.Q<<V.Q<<" H="<<H<<" A="<<A<<" B="<<V.B<<" D="<<V.D<<" F="<<V.F<<" N0="<<N0<<" N1="<<V.V<<endl;
  return nk.l>0&&nl.l>0&&(nm.l>=0||sq(nm).h<(nk*nl).l);
 }
 bool run(Block U,Block V,int depth=0){
  if(!isfinite(V.D.l)||V.D.l<=0||V.F.l<=0||U.D.l<=0||U.F.l<=0)return false;
  if(verify(U,V,I(0,0)))return true;
  double g=gm1.mid(),k1=this->k1.mid(),Q=V.Q.mid(),n1=nu.mid(),tt=t.mid();
  if(Q<1.e-10||n1<1.e-7)return false;
  double c=Q/(4*n1*(k1+2*g))+pow(tt*Q,2)/(4*V.D.l)+(operatorQ.mid()*Q-Q*Q/w.mid())/(4*V.F.l);
  double lin=Q*(4*g+mu.mid()/n1)/(2*(k1+2*g))-V.B.mid()*tt*Q/(2*V.D.l)-V.V.h/(2*V.F.l);
  double lam=clamp(lin/(2*c*n1),0.,20.);
  if(lam<1.e-8)return false;
  if(verify(U,V,I(lam)))return true;
  if((V.Q.l-U.Q.h)<.001||depth>=2||!verify(V,V,I(lam)))return false;
  Block M=coeff((U.Q+V.Q)/2);
  return run(M,V,depth+1)&&run(U,M,depth+1);
 }
};


thread_local long long rows;
int maxdepth=21;
thread_local int fn=-1;
bool ok(Box X,int depth,int last=-1){
 Eval G;
 if(!G.build(X))return true;
 bool split=G.m.h>.72;
 auto run=[&](int i){
  rows++;
  if(!G.setup(Rads[i]))return false;
  auto U=G.coeff(G.q0),V=G.coeff(G.q1);
  return G.run(U,V);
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
 double q[]={X.t.width()*(X.t.l>.40?2.0:1.),X.x.width()*2,X.a.width()*1.5,G.z.width()*.5,X.b.width()*1.2};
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
 assert(Rads.size()>=75);
 stable_sort(Rads.begin(),Rads.end(),[](Rad a,Rad b){return abs(a.l-.96)<abs(b.l-.96);});
 double XX[]={.11,.16,.20,.23,.24,.25,.28,.30,.335,.36,.38,.41,.45,.65,.80};
 double TT[]={0.,.18,.30,.42,.50,.55,.575,.62,.65,.68,.705,.72};
 for(int i=(int)size(XX)-2;i>=0;i--){
  xgrp=i;if(task>=0&&task!=i)continue;
  for(int j=(int)size(TT)-2;j>=0;j--){
   if(j<jmin||j>jmax)continue;checks=leaves=rows=0;maxlev=0;
   bool ck=ok(Box{rv(TT[j],TT[j+1]),rv(XX[i],XX[i+1]),rv(.11,.246),rv(.93,1.154),rv(.22,.24568)},0);
   cout<<(ck?"PASS":"FAIL")<<" "<<i<<" "<<j<<" "<<checks<<" "<<leaves<<" "<<rows<<" "<<maxlev<<" "<<clock()*.000001<<endl;
   if(!ck)return 1;
  }
 }
}
