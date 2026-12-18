// V178f T181b interval and affine mixed verifier
#include <bits/stdc++.h>

using namespace std;
using I=long long; using LQ=__int128;

constexpr int v173[2][7][9][5]={{{{1338,1316,202,1095,232},{1338,812,257,1122,238},{1338,683,303,1145,242},{1338,581,340,1163,246},{1338,507,404,1193,252},{1338,390,499,1235,261},{1338,319,586,1272,269},{1338,397,662,1302,276},{1338,476,733,1330,283}},{{2188,2220,829,2325,932},{2188,1455,1032,2122,957},{2188,1287,1207,2149,978},{2188,1162,1346,2171,994},{2188,1080,1586,2205,1021},{2188,957,1944,2253,1062},{2188,1176,2273,2292,1099},{2188,1454,2564,2324,1131},{2188,1738,2840,2352,1161}},{{2948,3262,1980,4099,2277},{2948,2121,2465,3278,2346},{2948,1933,2888,3196,2404},{2948,1805,3220,3207,2448},{2948,1736,3801,3223,2525},{2948,2071,4675,3241,2639},{2948,2743,5485,3249,2743},{2948,3399,6207,3252,2834},{2948,4071,6895,3251,2921}},{{3337,3137,2912,2814,3560},{3337,2585,3655,1717,3677},{3337,2670,4307,1689,3774},{3337,2769,4820,1664,3850},{3337,3007,5720,1649,3982},{3337,3504,7081,1620,4178},{3337,4286,8352,1571,4358},{3337,5142,9491,1520,4517},{3337,6037,10584,1471,4668}},{{3707,3762,4162,4364,5316},{3707,3044,5260,2414,5506},{3707,3197,6232,2369,5666},{3707,3364,6997,2332,5791},{3707,3748,8345,2308,6009},{3707,4714,10401,2262,6335},{3707,6000,12336,2185,6637},{3707,7295,14084,2107,6906},{3707,8683,15773,2033,7163}},{{3825,1391,10216,594,6358},{3825,1995,11454,107,6594},{3825,2608,12564,115,6793},{3825,3136,13441,122,6948},{3825,4158,14991,133,7220},{3825,5916,17368,149,7628},{3825,7770,19617,163,8007},{3825,9593,21660,175,8346},{3825,11475,23642,186,8671}},{{2714,773,7405,112,4176},{2714,1072,8084,87,4316},{2714,1367,8682,94,4434},{2714,1617,9151,99,4525},{2714,2095,9976,108,4684},{2714,2903,11227,121,4920},{2714,3741,12399,133,5138},{2714,4553,13452,143,5330},{2714,5383,14465,152,5513}}},{{{1338,1299,4,1113,0},{1338,793,0,1159,0},{1338,648,0,1197,0},{1338,530,0,1226,0},{1338,442,0,1275,0},{1338,296,0,1347,0},{1338,86,0,1410,0},{1338,0,0,1465,0},{1338,0,0,1515,0}},{{2188,2143,9,2123,0},{2188,1381,0,2211,0},{2188,1159,0,2284,0},{2188,978,0,2340,0},{2188,845,0,2436,0},{2188,621,0,2575,0},{2188,299,0,2697,0},{2188,14,0,2802,0},{2188,0,0,2899,0}},{{2948,3017,12,3166,0},{2948,1978,0,3299,0},{2948,1675,0,3411,0},{2948,1429,0,3496,0},{2948,1248,0,3642,0},{2948,942,0,3852,0},{2948,502,0,4038,0},{2948,113,0,4198,0},{2948,0,0,4345,0}},{{3337,2978,300,1904,0},{3337,2293,166,2044,0},{3337,2092,135,2162,0},{3337,1930,111,2252,0},{3337,1811,95,2406,0},{3337,1609,69,2629,0},{3337,1318,36,2826,0},{3337,1060,10,2996,0},{3337,839,0,3153,0}},{{3707,3440,270,2553,0},{3707,2629,143,2725,0},{3707,2392,113,2870,0},{3707,2200,90,2981,0},{3707,2059,76,3170,0},{3707,1819,51,3443,0},{3707,1473,20,3686,0},{3707,1168,0,3895,0},{3707,906,0,4087,0}},{{3825,103,4109,97,0},{3825,131,3872,107,0},{3825,156,3812,115,0},{3825,175,3764,122,0},{3825,208,3729,133,0},{3825,255,3670,149,0},{3825,297,3585,163,0},{3825,333,3510,175,0},{3825,366,3445,186,0}},{{2714,182,3644,79,0},{2714,215,3522,87,0},{2714,243,3490,94,0},{2714,264,3465,99,0},{2714,300,3447,108,0},{2714,353,3416,121,0},{2714,400,3372,133,0},{2714,441,3332,143,0},{2714,479,3298,152,0}}}};
constexpr int V173_S[]={870,900,940,966,985,1000,1060,1140};
constexpr int V173_T[]={0,180,230,270,300,350,420,480,530,575};

constexpr int J=32;constexpr I N=I(1)<<J;
struct R{
 I a,b;
 R():a(0),b(0){}
 R(I A,I B):a(A),b(B){}
 R(int i):a(N*i),b(N*i){}
 R(double v){I k=llround(v*100000000); auto w=LQ(N)*k; a=(w-99999999)/100000000;b=(w+99999999)/100000000;}
 double lo()const{return (double)a/N;}double hi()const{return (double)b/N;}double mid()const{return (double)(a+b)/(2*N);}
 explicit operator bool()const{return a<=b;}
};
ostream&operator<<(ostream&f,R x){return f<<'['<<x.lo()<<','<<x.hi()<<']';}
R en(I i){return {i,i};}
R lower(R x){return en(x.a);}R upper(R x){return en(x.b);}
R pt(double x){return en(llround(x*N));}
R span(R x,R y){return {x.a,y.b};}
R operator+(R x,R y){return {x.a+y.a,x.b+y.b};}
R operator-(R x){return {-x.b,-x.a};}
R operator-(R x,R y){return {x.a-y.b,x.b-y.a};}
R operator*(R x,R y){
 auto f=LQ(x.a)*y.a,g=LQ(x.a)*y.b,h=LQ(x.b)*y.a,k=LQ(x.b)*y.b;
 auto A=min(min(f,g),min(h,k))>>J,B=(max(max(f,g),max(h,k))+N-1)>>J;
 if(A<LLONG_MIN||B>LLONG_MAX){cerr<<"mul overflow: "<<x<<","<<y<<"\n";abort();} return {I(A),I(B)};
}
R inv(R x){
 if(x.a<3){cerr<<"inv! "<<x<<"\n";abort();}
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
Rad field0(R s,bool left){
 Rad v{};
 R HP,FP;
 R nu1=pl(s,{0,.60,1,1.06,1.11,1.18,1.23,1.29,1.36,1.44},{0,.444,.984,1.032,1.054,1.079,1.130,1.175,1.208,1.225},v.np);
 v.nu=0;R mnu;
 for(auto knot:{lower(s),upper(s)}){
   R p=0;R val=pl(knot,{0,.60,1,1.06,1.11,1.18,1.23,1.29,1.36,1.44},{0,.444,.984,1.032,1.054,1.079,1.130,1.175,1.208,1.225},p);
   if(knot.a==s.a){v.nu=knot*val;mnu=val;}else{v.nu=join(v.nu,knot*val);mnu=join(mnu,val);}
 }
 v.nu=v.nu+R(-10,10);v.rho=s.mid()<.6?R(1):v.np/(mnu+R(-10,10));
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
   R om=sm>=64?span(0,.015625):inv(s); if(sm>=64){qt=2.65*om;v.ph=sq(.67)+sq(.35)*2.65*om*(1-.125*mn(s,2.65))+(sq(.735)-sq(.67))*(1-1.18*om);v.hhp=0;}
   R A=span(frac(om.a,91,50),frac(om.b,91,50));
   R h=span(frac(om.a,7,10),frac(om.b,7,10));
   v.hlp=-.623*h*om;
   v.dh=.89*h*om-1.28*om+.35*qt*(1-.125*mn(s,2.65));
   v.flp=sm<1.015?.22:sm<1.18?.57:.65;
   v.df=sm<1.015?-.45-.12*om:sm<1.18?-.10-.47525*om:-.085-.49295*om;
   R I=1.06*sq(.623)/1.58;
   v.pl0=.2079*A+I*(A-sq(h*om))+.0549*(1-A)/1.82;
   if(sm>=1.015)v.pl0=v.pl0+.2765*(1-A*R(4412940360LL,4412940361LL))/1.82;
   if(sm>=1.18)v.pl0=v.pl0+.0976*(1-A*R(5804771309LL,5804771310LL))/1.82;
   if(sm<64){
    R B=.2079+I-R(.0549)/1.82;
    R D=R(.0549)/1.82;
    if(sm>=1.015){B=B-.2765*R(4412940360LL,4412940361LL)/1.82;D=D+R(.2765)/1.82;}
    if(sm>=1.18){B=B-.0976*R(5804771309LL,5804771310LL)/1.82;D=D+R(.0976)/1.82;}
    R val=D+B*A-I*sq(h*om);
    R der=1.82*B*A-3.40*I*sq(h*om); // s^-1.82 derivative in log om
    if(der.b<0||der.a>0){
   
       // shared A,h rounding direction at endpoints corrected below
       auto g=[&](R u){return D+B*frac(u.a,91,50)-I*sq(frac(u.a,7,10)*u);};
       val=join(g(lower(om)),g(upper(om)));
    }
    v.pl0=val;
   }
   v.plp=.0065-.82*v.pl0+.06*sq(v.hlp);
 }
 return v;
}

Rad field(R s,bool left){
 static map<pair<I,I>,Rad> cache;
 auto key=make_pair(s.a,s.b); auto i=cache.find(key);
 if(i!=cache.end())return i->second;
 return cache[key]=field0(s,left);
}
// offslot moment enclosure
R hinge(R y){return sq(.73)*.33*cb(pos(y-.18)/.55);}
R gy(R y){return y.b<=R(.73).b?hinge(y):y.a>=R(.73).a?sq(y)*mn(.36,.33+.3*(y-.73)):span(hinge(lower(y)),sq(upper(y))*mn(.36,.33+.3*(upper(y)-.73)));}
struct Geo{
 R s,be,t,x,a,b,w,z,z0,tau,tp,M,m,Q,V,TT,TD,ai,di,S,uuu,HH;
 bool prep(Box box){
   s=box[0];be=box[1];x=box[2];t=box[3];a=box[4];
   R i=cl((x-.25)/.13);
   tau=i*(1+.35*(1-i));
   tau=join(lower(i)*(1+.35*(1-lower(i))),upper(i)*(1+.35*(1-upper(i))));
   tp=x.mid()>.25&&x.mid()<.38?(1.35-.7*i)/.13:R(0);
   z0=.93+.03*tau;
   z=.25+be*(z0-.25);
   if(z.b<R(.65).a)return false;
   z=mx(.65,z);
   R w0=1-sq(t),u0=x-cb(t);
   if(u0.b<=0)return false;
   a=span(mx(.1338,mx(lower(a),lower(z/(t+root(53*w0))))),mn(.24568,mn(upper(a),upper(z*pos(u0)/(t*pos(u0)+sq(w0))))));if(!a)return false;
   b=span(mx(.22,lower(a)),mn(.24568,2*upper(a)));if(!b)return false;
   R y=lower(a/b);
   M=mn(1.314,upper(a/.22*(2-.0484*(2*mx(0,mn(1,lower(a/.22)))-.407))));
   
   if(x.b<=R(.38).b&&z.b<R(.745).a)return false;
   if(y.a>=R(.785).b)M=mn(M,1.310);
   if(y.a>=R(.805).b)M=mn(M,1.302);
   if(upper(a/.22).b<=R(.71).a)M=mn(M,1.310);
   if(y.a>=R(.78).b)M=mn(M,1.325-.28*(y-.78));
   if(y.a>=R(.805).b)M=mn(M,1.315-.49*(y-.805));
   if(y.a>=R(.84).b)M=mn(M,1.291-.95*(y-.84));
   if(y.a>=R(.87).b)M=mn(M,1.256-1.35*(y-.87));
   if(y.a>=R(.90).b)M=mn(M,1.207-1.8*(mn(y,.930)-.90));
   if(y.a>=R(.935).b)M=mn(M,1.16);
   M=upper(M);
   int dcap=min(I(54),M.b/sq(a).a); if(dcap<17)return false;M=upper(mn(M,dcap*sq(a)));
   w=1-sq(t);if(w.a<=0)abort();
   ai=a-z*t;di=t*(t-x);
   R h=z-a*t;
   TT=upper(M-sq(z)-sq(ai)/w);if(TT.b<0)return false;
   uuu=x-cb(t);S=h/a;
   if(S.b<=0||uuu.b<=0||upper(uuu*S).b<sq(w).a)return false;
   R g=(z-a*t)*uuu/w-a*w;
   if(g.b<0)return false;
   TD=-pos(g);
   R n=upper(M-sq(a));
   if(n.b<=0)return false;
   R tail=upper(w-sq(h)/n);
   if(tail.b<0)return false;
   R hmin=pos(lower(h));R umax=pos(upper(uuu)),Smax=upper(S),wmin=lower(w);
   R cap=upper(a*h/n+root((1-sq(a)/n)*tail));
   if(cap.a==0)cap=R(.000001);
   R X=lower(uuu)*sq(n)-upper(a)*hmin*(3*w*n-2*sq(hmin));
   // max cubic off-axis for n/a² slots
   if(X.a>0&&sq(X).a>(sq(n-2*sq(a))*cb(n*tail)/(n-sq(a))).b)return false;
   I lo=0,hi=cap.b;
   for(int iter=0;iter<14;++iter){
    R r=en((lo+hi)/2);
    if(r.a>=Smax.b || (r*Smax).a>=wmin.b&&((umax-cb(r))*(Smax-r)).b<sq(pos(wmin-sq(r))).a)hi=r.b;
    else lo=r.a;
   }
   m=en(hi); if(x.b<=R(.25).b){if(t.a>R(.575).b)return false;m=mn(m,upper(.575));}
   R hg=m*Smax-wmin;
   HH=hg.a<=0?R(0):lower(mx(0,mn(.179,(m*wmin-umax)/hg)));
   R me=m-HH;
   auto wgh=m.b<=R(.18).a?R(0):m.b>R(.73).a?upper(mx(gy(.73)/sq(.73-HH),gy(.83)/sq(.83-HH))):upper(gy(m)/sq(me));
   R U=pos(umax-2*HH*wmin+sq(HH)*Smax);
   Q=upper(mn(umax*gy(m)/sq(m),wgh*U));
   V=upper(m*umax-2*HH*(m*wmin-umax)+sq(HH)*(m*Smax-wmin)-sq(pos(uuu))/w);
   if(V.b<0||sq(TD).a>(V*TT).b)return false;
   if(m.b<=R(.18).a)Q=0;
   TD=mx(TD,-root(TT*V));
   R mmmin=lower(sq(z)+sq(ai)/w);
   if(V.b>300&&TD.b<0)mmmin=mx(mmmin,lower(mmmin+sq(TD)/V));
   if(mmmin.a>R(1.290).b)b=span(lower(b),mn(upper(b),upper(a/.680)));
   if(mmmin.a>R(1.294).b)b=span(lower(b),mn(upper(b),upper(a/.690)));
   if(mmmin.a>R(1.300).b)b=span(lower(b),mn(upper(b),upper(a/.700)));
   if(mmmin.a>R(1.305).b)b=span(lower(b),mn(upper(b),upper(a/.710)));
   if(!b)return false;
   for(int j=0;j<4;++j){b=span(lower(b),mn(upper(b),upper(a*(2-.0484*(2*mx(.50,a/upper(b))-.407))/mmmin)));if(!b)return false;}
   return true;
 }
};
struct Jet{
 R A,H,L,C,E,R0,D,nu,rho,tg,gp,gt,avg,bta;
};
R derh(R t){return R(3)*sq(.73)*.33*sq(pos(t-.18))/.55/.55/.55;}
R rbase(R b){return sq(b)*(1+(.18+.40*b+.30*ss(b))*(1-b));}
R rder(R b){
 // 2.36b+.66b²−1.6b³+1.8b^5−2.1b^6
 return 2.36*b+.66*sq(b)-1.6*cb(b)+(1.8-2.1*b)*ss(b)*b;
}
R rderopt(R b){
 R m=en((b.a+b.b)/2);
 R d=2.36+1.32*b-4.8*sq(b)+(9-12.6*b)*ss(b);
 return d.b<0?span(rder(upper(b)),rder(lower(b))):d.a>0?span(rder(lower(b)),rder(upper(b))):rder(m)+d*(b-m);
}
struct Fields:Geo{
 Rad p;
 R r,dr,rz,X,eta,etar,phi,phis,U,Uz,Ux,F,Fz,Fx,uu,us,uz,mu,vsub;
 R c,cs,cx,cz,da,era,Dfloor,Dceil;
 bool left,active,cros=false;
 bool setup(Box box){
  if(!prep(box))return false;
  double sm=s.mid();
  left=sm<1;active=x.mid()<.25;
  p=field(s,left);
  r=span(rbase(lower(be)),rbase(upper(be)));dr=rderopt(be);
  rz=dr/(z0-.25); X=.09*tp*be;
  R r5=ss(r)*r;
  R rr=R(.25)-sq(r-.5);
  eta=.2*rr*(1-.4*r5);etar=.2*((1-2*r)*(1-.4*r5)-2*r5*(1-r));
  phi=sm<.72?R(1):(sm<.90?pos(R(3.6)/s-4):R(0));
  phis=sm<.72?1:sm<.90?-4:0;
  R ox=pos(be-.84)/.16,xb=.22*(1-be)*ss(ox),xprime=.22*cb(ox)*(R(4)*(1-be)/.16-ox);
  R el=be-.990+.050*(1-tau);R yg=cl((el.b<0?R(0):el.a>0?R(1):span(0,1)));
  U=.10*tau*pos(el)-(1-sq(tau))*xb;
  Uz=(.10*tau*yg-(1-sq(tau))*xprime)/(z0-.25);
  Ux=tp*(.10*pos(el)-.005*tau*yg+2*tau*xb);
  da=(z0-.25)*(1-be);
  R tide=mn(2.4,1.75+3*da);
  R AZ=1.75+6*da;
  if(da.a>R(.21666667).b)AZ=2.4;
  else if(da.b>R(.21666666).a)AZ=join(AZ,2.4);
  F=-da*(tide+tau*(2.4-tide));
  Fz=2.4+(AZ-2.4)*(1-tau);
  Fx=-.09*tp*Fz-3*tp*da*(2.4-tide);
  // U cure z>=.65
  us=sm>=1.18&&sm<1.55?R(.027):R(0);
  mu=left?R(1):sm>=64?span(0,.00024415):inv(sq(s));
  vsub=left?R(1):sm>=64?span(0,.015625):inv(s);
  c=cs=cx=cz=0;era=0;
  if(sm<1.14){
   R V=.018+.035*cl((x-.23)/.07)+.1*pos(mn(s,1)-.94);
   R tr=left?R(1):(1.14-s)/.14;
   R jx=cl((x-.25)/.11), js=cl((s-.76)/.18);
   R C=V*tr,p0=.30+.20*pw(mn(s,1),8),dp=left?R(1.60)*pw(s,7):R(0);
   R dx=0;
   R h=C-p0*da;
   if(h.b>0){
    R use=R(1);cros=h.a<0;
    c=pos(h);
    cs=use*((left?(sm>.94?R(.10):R(0)):-V/.14)-dp*da);
    cx=use*((x.mid()>.23&&x.mid()<.30?.5*tr:R(0))-.03*p0*tp-dx*da);
    cz=p0*use;
   }
  }
  Dfloor=mx(-.073538+.05*(.24568-upper(b)),-.07426+.24*(.24568-upper(b)))+.055*(lower(a)-.11);
  Dceil=-.05384-.450*(lower(b)-.22)-.047*(lower(b)-upper(a));
  return true;
 }
 R es,el,ed,e,h0,hs,hz,bref;
 bool wed=false;
 Jet jet(bool high){
   R fD=(high?Dceil:Dfloor)+.08*pos(.25-x)+.035*pos(.30-mx(.25,x));
   R dd=x.mid()<.25?R(.08):x.mid()<.30?R(.035):R(0);
   R btx=b*t;
   R d0=btx*s/(1-b*mn(s*t,2.10));
   R AL=p.plp-d0*sq(p.hlp)+(left?fD:-fD*mu);
   R AH=p.hhp.a==0?R(0):pos(-.35*p.hhp*s*(.25-btx)/(1-b*mn(s*t,2.10))); // when st>2.1, lower
   R hf=p.hlp+r*0;
   R A=r*AL+(1-r)*AH+(R(.25)-sq(r-.5))*(sq(p.flp-p.fhp)+(1+d0)*sq(p.hlp-p.hhp))-(left?eta:R(0))+phis*U;
   R pl=p.pl0+mu*fD;
   R H=r*pl+(1-r)*p.ph-eta*vsub+phi*U-z*F-.035;
   if(t.b<=R(.30).b&&x.a>=R(.30).a)H=H+.0043;
   R N=sq(rz)*(sq(p.df)+(1+d0)*sq(p.dh));
   R L=rz*(pl-p.ph-etar*vsub-2*((p.fhp+r*(p.flp-p.fhp))*p.df+(1+d0)*(p.hhp+r*(p.hlp-p.hhp))*p.dh))+phi*Uz;
   if(s.mid()>=64){
    // d0 <= .510 t s, |hhp|=0, |hlp|<=.623 s^-1.7, |dh|<=.660/s
    R g=span(0,.015625);
    R k=span(0,.055);
    AL=p.plp-.51*sq(.623)*t*g*sq(k)-fD*mu;
    A=r*AL+(R(.25)-sq(r-.5))*(sq(p.flp-p.fhp)+sq(p.hlp));
    N=sq(rz)*(sq(p.df)+sq(p.dh)+.51*t*sq(.660)*g);
    L=rz*(pl-p.ph-etar*vsub-2*((p.fhp+r*(p.flp-p.fhp))*p.df+r*p.hlp*p.dh+span(0,.510)*t*r*.623*k*g*.660));
   }
   R C=Fz-N;
   R E=3*(dd*r*mu-Ux*phi)+X*L;
   R R0=2*X*N+Fx,D=-sq(X)*N;
   A=A-z*us;L=L-us;
   R q=sq(s),B=a*b;
   R delta=q-1+b*s*x,fix=pos(z*x-a);
   A=A+b*s*fix*(2*c+s*cs);
   H=H-c*((q-1)*z+B*s);
   L=L+2*c*(q+b*s*x)+s*delta*cs+b*s*fix*cz;
   C=C+delta*cz;
   E=E-3*b*s*(c*z+cx*fix);R0=R0+3*(b*s*c+delta*cx);
   if(active){
    H=H-.008;
    double sm=s.mid();
    if(sm>.77&&sm<1.32){
     int j=sm<.87?0:sm<.94?1:sm<.966?2:sm<.985?3:sm<1?4:5;
     int tab[][5]={{1100,1850,300,1000,200},{2400,2500,3400,3000,1400},{3200,5000,8000,4400,3500},{3600,7500,13000,3000,5700},{4000,11000,20000,4000,9000},{4000,11000,22000,500,9000}};
     int fine[][5]={{1050,1700,180,900,180},{2350,2400,2400,2650,1300},{3150,3900,5700,4250,3300},{3500,4200,9300,2900,5300},{3920,5800,14000,4300,7900},{3920,5900,16000,450,8100}};
     int *hh=t.b<=R(.42).b?fine[j]:tab[j];
     int v17[5];if(sm>.87&&sm<1.14){
       int si=0,ti=0;while(si<6&&sm>V173_S[si+1]*.001)++si;
       while(ti<8&&t.mid()>V173_T[ti+1]*.001)++ti;
       for(int l=0;l<5;++l)v17[l]=x.b<=R(.218217).a?v173[1][si][ti][l]:max(v173[0][si][ti][l],v173[1][si][ti][l]);
       if(sm>=1.015&&sm<1.06&&t.mid()>=.5){
         int newer[5]={3431,7922,18215,185,6701}, newer2[5]={3431,7174,17361,178,6570};
         for(int l=0;l<5;l++)v17[l]= t.b<=R(.55).b?newer2[l]:newer[l];
       }
       hh=v17;
     }
     H=H-.000001*r*hh[0];A=A-.000001*r*hh[1];L=L+.000001*rz*span(-hh[2],hh[3]);C=C-.000001*sq(rz)*hh[4];
    }
   }
   if(wed){
    R bs=bref*s,dt=1+d0;
    R den=s*(1-bs*x),cost=(2*h0-e)*e/den;
    R um=2*((h0-e)/den+dt*hs),zi=2*e/den;
    A=A+es*(um-dt*es)+hs*zi-cost*(1-2*bs*x)/den;
    H=H+cost/s;um=um-2*dt*es;
    R cf=zi+2*dt*es;
    L=L+el*um+hz*cf;
    E=E-ed*um+X*hz*cf-cost*3*bs/den;
    C=C+dt*el*(2*hz-el);
    R0=R0+2*dt*(hz*(ed-X*el)-el*ed);
    D=D-dt*ed*(2*X*hz+ed);
   }
   R gt=gy(t),gp=t.mid()<.73?derh(t):2*t*mn(.36,.33+.30*(t-.73))+(t.mid()<.83?.30*sq(t):R(0));
   R go=t.mid()<.18?R(0):gt/t;
   return {A,H,L,C,E,R0,D,p.nu,p.rho,t*gt,gp,gt,go,be};
 }
};
// support and hinge dual
struct Test: Fields{
 R arm,kRestore;
 R B0,A0,BB,nu,D0,F0,I0,gam,kap,wK,Wt,H,A,L,C,E,R0,Dx,bw,Qo,L0,Dw,Dr,Sc,TG0,TG1,DGu,Vg,bgt;
 void hinge_params(Jet j){
  L=j.L;A=j.A;C=lower(j.C);E=j.E;R0=j.R0;Dx=j.D;
  H=lower(j.H-j.nu*j.tg);
  nu=j.nu;bw=j.rho;
  arm=kRestore=0;
  bool cheaper=active&&nu.a>=R(.70).b&&t.b<=R(.44).b;
  if(active){R jx=.38*mn(.007465,pos(.25-x)),h0=mx(.30,.5*(t+.30)); R kc=mn(.008,upper(jx*pos(6*mx(t,m)-3*x)));
   if(cheaper){arm=upper(6*jx*pos(t-h0)*sq(w));kc=upper(jx*pos(6*h0-3*x));}
   kRestore=lower(.008-kc);H=H+kRestore;}
  B0=lower(H+nu*j.avg);
  R ip=inv((z-a*t)/a);
  bool small=m.b<=R(.73).a&&t.mid()<.73;
  I0=t.mid()<.18?R(0):lower(2*nu*sq(w)*j.avg/t*(ip+(small?sq(a)/((M-sq(a))*t):R(0))));
  if(m.b<=R(.18).a&&t.mid()>.18&&(t*S-w).a>0)I0=mx(I0,lower(2*nu*sq(w)*j.avg/(t*S-w)));
  R k=m.b<R(.73).a?3*m/(mx(.00001,m-.18)):m.b<R(.83).a?R(2.66):R(2);
  if(m.b<=R(.18).b)k=R(3);
  kap=lower(mn(12,k));
  gam=1;
  if(m.a>R(.18).b&&small){
    if(t.mid()<=.18)gam=mn(8,m/mx(.0001,m-t));
    else{
      R v=mn(4,(1-R(.18)/t)/mx(.0001,1-R(.18)/m));
      gam=mn(8,R(.18)/t*(1+v+sq(v))/mx(.0001,1-R(.18)/m));
    }
  } else if(m.a>R(.18).b&&t.mid()<=.18)gam=1+t/m;
  gam=lower(gam); if(cheaper){kap=lower(kap-.13);gam=lower(gam-.065);}
  // for any chosen shift use fixed lower k,gamma
  Dw=lower(w*(H+w*nu*j.gp+2*sq(t)*B0)+sq(t)*I0-arm);
  F0=lower(3*H+2*nu*j.avg);
  A0=lower(A+2*w*B0+I0);
  BB=4*t*w*B0-bw*nu*w*j.gt+2*t*I0;
  Sc=upper(M-sq(z));
  if(small&&m.a>R(.18).b){
    R vr=(m-.18)*(m-HH)/(m+.36-3*HH);
    R K=inv(m+vr),U=gy(m)/sq(m-HH),V=mx(0,w-2*HH*S+(M/sq(a)-1)*sq(HH));
    TG0=upper(a*(1-m*K)*U*V);TG1=upper(a*K-(z-a*t)/w);
    DGu=upper(m-uuu/w);Vg=upper(gy(m)/m);
  }
  bgt=j.gt;
 }
 bool verify(R Q0,R lam,R ell,R floorC=R(.15)){
  R hleft=lower(H-nu*upper(Q0));if(hleft.a<=0)return false;
  R cut=pos(floorC-C),Dshift=cut*Sc;
  R ct=C+cut;
  R D=lower(Dw-nu*w*(1+2*sq(t))*Q0-w*Dshift),F=lower(F0-3*nu*Q0-Dshift);
  if(F.a<=0||D.a<=0)return false;
  R J=2*gam-sq(4*gam+bw-lam)/(4*(kap+2*gam));
  R A1=lower(A0+nu*Q0*(J-2*w)),B=BB+nu*Q0*t*(lam-4*w);
  R omega=upper(-Dx+sq(R0)/(4*ct));
  R wt=lower(1-omega*(sq(di)/D+V/F));if(wt.a<=0)return false;
  R l=ell,e=(ell-L)*R0/(2*ct)-E;
  R JI=l*ai+e*di-B;
  R λ=nu*lam;
  R DI=l*TD+e*span(0,V);
  R loss=upper(sq(l)*TT+sq(e)*V+2*l*e*TD);
  if(lam.b){
    if(l.a<0||lam.a<0||m.b>R(.73).a||t.mid()>=.73||m.a<=R(.18).b)return false;
    R DG=span(0,DGu*Q0),TG=mn(0,TG0+TG1*Q0);
    if(e.b>0)loss=loss+upper(2*e*λ*DG);
    loss=pos(upper(loss+λ*(2*l*TG+λ*Q0*(Vg-Q0/w))));
    DI=DI+λ*DG;
  }
  loss=pos(loss);
  // Separate estimate via d^2<=V(...) if smaller.
  R g=lower(A1-.25*(sq(l-L)/ct+sq(JI)/D+loss/F+omega*sq(di*JI/D+DI/F)/wt));
  if(debug)cerr<<"test Q "<<Q0<<" lam "<<lam<<" ell "<<ell<<" g "<<g<<" "<<A1<<" "<<B<<" "<<D<<" "<<F<<" I2 "<<loss<<" JI "<<JI<<" DI "<<DI<<" wt "<<wt<<"\n";
  return g.a>200;
 }
 double choice(R Q0,double lam=0,double floorC=.15){
  double n=nu.mid(),u=Q0.mid(),k=C.mid(),j=max(floorC,k);
  double w1=w.mid(),t1=t.mid(),v=V.mid(),d=di.mid(),a1=ai.mid(),vv=TD.mid(),r=R0.mid()/(2*j),l=L.mid();
  double D=max(.001,Dw.mid()-n*w1*(1+2*t1*t1)*u-w1*max(0.,j-k)*Sc.mid());
  double F=max(.001,F0.mid()-3*n*u-max(0.,j-k)*Sc.mid());
  double O=-Dx.mid()+j*r*r;
  double wt=max(.01,1-O*(d*d/D+v/F));
  double e=-l*r-E.mid();
  double λ=n*lam;
  double p=a1+r*d,q=e*d-BB.mid()-n*u*t1*(lam-4*w1);
  double P=vv+r*v,S=e*v+λ*DGu.mid()*u;
  double tg=lam?min(0.,TG0.mid()+TG1.mid()*u):0;
  double den=1/j+p*p/D+(TT.mid()+2*vv*r+v*r*r)/F+O*pow(d*p/D+P/F,2)/wt;
  double num=-l/j+p*q/D+(P*e+λ*(tg+r*DGu.mid()*u))/F+O*(d*p/D+P/F)*(d*q/D+S/F)/wt;
  return max(-2.,min(2.,-num/den));
 }
 R mfull,Wp,Qmin,HH1,Zc,Lbar,Sb,G4,GF,Tlin,GSN,Mgap,KappaRatio,Δ,Glo,Dstar,mmhi;
 bool proxy(){
   if(t.mid()>.62||m.b>R(.73).a||m.a<=R(.24).b||TT.a<=0)return false;
   R m0=lower(pos(uuu)/w);
   I lo=m0.a,hi=m.b;if(lo>hi)return false;
   if(lower(S*uuu).a>sq(w).b)for(int k=0;k<14;k++){
    R u=en((lo+hi)/2);
    if((u*S).b<w.a||((lower(uuu)-cb(u))*(lower(S)-u)).a>=sq(pos(upper(w)-sq(u))).b)lo=u.a;
    else hi=u.b;
   }
   R mm=R(lo,m.b);mfull=mm;if(mm.a<R(.24).b||lower(w).a<=sq(mm).b)return false;
   if((z-a*(t+mm)).a<=0)return false;
   R h=a*(w-sq(mm))/(z-a*(t+mm));
   if(h.b>=R(.18).a||h.a<=0)return false;
   R γ=hinge(mm),d=mm-h;
   Lbar=mm*h/a;KappaRatio=γ/(mm*d);
   Sb=sq(d)*sq(a)*(w-sq(mm))/(sq(h)*w); if(Lbar.a>0)Sb=mx(Sb,lower(-TD/Lbar)),Sb=mn(Sb,upper(-TD/Lbar));
   Mgap=upper(pos(M-2*sq(a)-sq(z-a*(t+mm))/(w-sq(mm))));
   Mgap=upper(mn(Mgap,pos(TT-Sb)));R rate;
   rate=((.54-2*h)*mm-.18*h)/(sq(mm)*(mm+.36-3*h));G4=R(0);
   GF=upper((z-a*t)/w-a*rate);Glo=lower((z-a*t)/w-a/mm);Dstar=upper((1-mm*rate)*mm);mmhi=upper(mm);
   Tlin=lower(mm-uuu/w);
   GSN=upper(γ/mm*(2*sq(mm)/w-1));
   Δ=upper(m*hinge(m));
   R Wprime=γ/sq(mm-h)*(mm+.36-3*h)/((mm-.18)*(mm-h));
   Wp=upper(Wprime);if(Sb.a<=0)return false;
   Qmin=lower(pos(mm*γ-Wprime*sq(Lbar)*mn(Mgap,Sb*Mgap/(Sb+Mgap))));
   return true;
 }
 R rr0,ff0,ii0,nn0;
 bool shear=false;
 bool at(R q0,R lam,R el,bool end,R floorC=R(.10),R σ=R(.22)){
  R λ0=shear?Lbar:R(0),Lt=L+λ0*E,Ct=lower(C-λ0*R0+sq(λ0)*Dx),Rt=R0-2*λ0*Dx;
  R cut=pos(floorC-Ct),Dshift=cut*Sc,ct=Ct+cut;
  R ω=upper(-Dx+sq(Rt)/(4*ct));
  R e=(el-Lt)*Rt/(2*ct)-E,l=el+λ0*e;
  R d1=di+λ0*ai, v1=shear?upper(sq(Lbar)*Mgap):V;
  
  R λ=lam*nu;
  R I2=upper(sq(el-(Lbar-λ0)*e-Lbar*λ*KappaRatio)*Sb+Mgap*(sq(l)+2*pos(l)*λ*G4+2*pos(-e)*λ*sq(mmhi)*G4/lower(a)));
  R DQ=upper(-sq(e)/Wp+2*λ*(pos(l)*GF-pos(-l)*Glo-pos(e)*Tlin+pos(-e)*DGu+pos(-e)*Dstar)+sq(λ)*GSN);
  I2=upper(I2+pos(DQ)*(Δ-q0));
  R hh=lower(H-nu*q0),b0=lower(B0-nu*q0);
  R D=lower(w*(hh+w*nu*gpx+2*sq(t)*b0)+sq(t)*I0-w*Dshift-arm-ω*sq(d1)/σ);
  R F=lower(3*hh+2*nu*gbx-Dshift-ω*v1/(1-σ));
  if(F.a<1||D.a<1)return false;
  R J=2*gam-sq(4*gam+bw-lam)/(4*(kap+2*gam));
  R A1=lower(A+2*w*b0+I0+nu*J*q0);
  R B=4*t*w*b0-bw*nu*w*bgt+2*t*I0+λ*t*q0;
  R JI=el*ai+e*d1-B;
  R rr=lower(4*A1-sq(el-Lt)/ct-sq(JI)/D);
  R n1=lower(rr*F-I2);
  if(debug)cerr<<" end "<<end<<" A1 "<<A1<<" D "<<D<<" ν "<<nu<<" F "<<F<<" I2 "<<I2<<" n1 "<<n1<<" q0 "<<q0<<" ls "<<l<<"\n";
  if(n1.a<=200)return false;
  if(end){rr0=rr;ff0=F;ii0=I2;nn0=n1;return true;}
  R nm=lower(rr*ff0+rr0*F-I2-ii0);
  return nm.a>=0||sq(nm).b<(4*nn0*n1).a;
 }
 R gpx,gbx;
 bool cover(R q,int depth=0){
  double opt=choice(q);
  if(verify(q,0,pt(opt)))return true;
  if(q.a>0&&m.b<=R(.73).a&&t.mid()<.73&&m.a>R(.18).b){
   for(double v:{1.45,1.,.5,2.,2.5}){
     R li=pt(max(0.,choice(q,v)));
     if(verify(q,R(v),li))return true;
   }
  }
  if(depth<5&&q.b-q.a>2000){
   I h=q.a+(q.b-q.a)/2;
   return cover({h,q.b},depth+1)&&cover({q.a,h},depth+1);
  }
  return false;
 }
 bool interval(R q1,R q2,int depth=0){
  if(q1.a>q2.b)return false;
  shear=true;
  double q=q2.mid(),n=nu.mid(),chi=Lbar.mid(),nu2=chi*KappaRatio.mid(),sb=Sb.mid(),mg=Mgap.mid();
  double tt=t.mid(),ww=w.mid();
  double lt=L.mid()+chi*E.mid(),rt=R0.mid()-2*chi*Dx.mid(),ct=C.mid()-chi*R0.mid()+chi*chi*Dx.mid();
  double cut=max(0.,.1-ct);ct+=cut;double om=-Dx.mid()+rt*rt/(4*ct);
  double dd=di.mid()+chi*ai.mid();
  double dd0=Dw.mid()-n*ww*(1+2*tt*tt)*q-ww*cut*Sc.mid()-om*dd*dd/.22;
  double ff=F0.mid()-3*n*q-cut*Sc.mid()-om*chi*chi*mg/.78;
  if(dd0<.0001||ff<.0001||ct<.1-1e-6)return false;
  double del=(q2.mid()-q1.mid())*.16;
  auto score=[&](double lam,double el){
    double e=(el-lt)*rt/(2*ct)-E.mid(),l=el+chi*e;
    double JI=el*ai.mid()+e*dd-BB.mid()-tt*n*q*(lam-4*ww);
    double I=sb*pow(el-nu2*n*lam,2)+mg*l*l;
    double dq=2*n*lam*(l*GF.mid()-e*Tlin.mid())+n*n*lam*lam*GSN.mid();
    return pow(el-lt,2)/ct+JI*JI/dd0+(I+dq*del)/ff+n*q*pow(4*gam.mid()+bw.mid()-lam,2)/(kap.mid()+2*gam.mid());
  };
  double m0=score(0,0),m1=score(1,0),m2=score(0,1),h=(score(1,1)-m1-m2+m0)/2;
  double ll=(m1+score(-1,0))/2-m0,ee=(m2+score(0,-1))/2-m0;
  double b1=(m0+ll-m1)/2,b2=(m0+ee-m2)/2,det=ll*ee-h*h;
  if(det<1e-8||ll<=0||ee<=0)return false;
  double lam=max(.02,min(4.,(ee*b1-h*b2)/det));
  auto go=[&](double u){double el=(b2-h*u)/ee;
    if(fabs(el)>2)return 0;
    auto ee=pt(el),p=pt(u);
    if(!at(q2,p,ee,true))return 0;
    return at(q1,p,ee,false)?2:1;
  };
  int got=go(lam);
  if(got==2)return true;
  if(!got&&depth<2&&go(min(4.,1.1*lam))==2)return true;
  if(depth>=2||q2.b-q1.a<10000)return false;
  if(!got&&depth>=1)return false;
  R qm=en((q1.a+q2.b)/2);
  return interval(qm,q2,depth+1)&&interval(q1,qm,depth+1);
 }
 bool branches(){
   if(s.a<=R(.98).b||s.b>=R(1.10).a||da.b>=R(.12).a){
      wed=false;
      if(!assess(false)||!assess(true))return false;
   }
   if(s.b<R(.98).a||s.a>R(1.10).b||da.a>R(.12).b)return true;
   R ea[6]={.085*da,.09*(x-.25),.017*(.38-x),.014*(.12-da),.020*(1.10-s),.034*(s-.98)};
   R ex[6]={.085*.03*tp,.09,-.017,-.014*.03*tp,0,0};
   R ez[6]={-.085,0,0,.014,0,0};
   R et[6]={0,0,0,0,-.020,.034};
   hs=p.hhp+r*(p.hlp-p.hhp);hz=rz*p.dh;
   h0=1.28-.35*s*(1-.125*s)+s*r*p.dh;
   e=ea[0];for(int i=1;i<6;i++)e=mn(e,ea[i]);
   e=pos(e);
   wed=true;
   for(int i=0;i<6;i++)if(ea[i].a<=e.b){
     es=et[i];el=ez[i]/s;ed=3*ex[i]/s;
     if(!assess(false)||!assess(true))return false;
   }
   return true;
 }
 bool run(){
   if(!branches())return false;
   if(!cros)return true;
   R t0=c,t1=cx,t2=cs,t3=cz;c=cx=cs=cz=0;
   bool yes=branches();c=t0;cx=t1;cs=t2;cz=t3;return yes;
 }
 bool assess(bool high){
   auto j=jet(high);
   if(debug)cerr<<"jet "<<j.A<<" "<<j.H<<" "<<j.L<<" "<<j.C<<" "<<j.E<<" "<<j.R0<<" "<<j.D<<" H/Q "<<Q<<" V "<<V<<" tcap "<<TT<<" m "<<m<<"\n";
   hinge_params(j);
   if((H-nu*Q-kRestore-(t.b<=R(.30).b&&x.a>=R(.30).a?R(.0043):R(0))).a<=0)return false;
   if(!verify(0,0,pt(choice(0))))return false;
   if(verify(Q,0,pt(choice(Q))))return true;
   if(m.b>R(.73).a||t.mid()>=.73||Q.a<500)return false;
   if(!proxy())return false;
   gpx=j.gp;gbx=j.avg;
   if((H-nu*Δ).a<=0)return false;
   if(t.mid()<.35)return interval(Qmin,Δ);
   for(double v:{1.28,1.67,.95}){
    shear=false;
    R li=pt(choice(Δ,v));
    if(at(Δ,R(v),li,true)&&at(Qmin,R(v),li,false))return true;
    if(x.a>R(.295).a&&t.mid()<.35){
      shear=true;
      R ell=pt(li.mid()-Lbar.mid()*((li.mid()-L.mid())*R0.mid()/(2*max(.1,C.mid()))-E.mid()));
      if(at(Δ,R(v),ell,true)&&at(Qmin,R(v),ell,false))return true;
    }
   }
   return false;
 }
};

// centered affine enclosures, 32 fractional bits; center and slopes rounded down.
struct No{};
struct AF{
 I c=0,e=0,u[5]={};
 AF(){}
 AF(R r){if(!r)throw No{};c=(r.a+r.b)>>1;e=r.b-c;}
 AF(double v):AF(R(v)){}
 AF(int v):AF(R(v)){}
 AF(R r,int j):AF(r){u[j]=e;e=0;}
 double mid()const{return double(c)/N;}
 I rad()const{return e+abs(u[0])+abs(u[1])+abs(u[2])+abs(u[3])+abs(u[4]);}
 R range()const{I w=rad();return {c-w,c+w};}
};
AF operator+(const AF&x,const AF&y){
 AF z; z.c=x.c+y.c;z.e=x.e+y.e;
 for(int j=0;j<5;j++)z.u[j]=x.u[j]+y.u[j];return z;
}
AF operator-(const AF&x){
 AF z;z.c=-x.c;z.e=x.e;
 for(int j=0;j<5;j++)z.u[j]=-x.u[j];return z;
}
AF operator-(const AF&x,const AF&y){return x+(-y);}
I fit(LQ p){if(p>LLONG_MAX||p<LLONG_MIN)throw No{};return I(p);}
AF operator*(const AF&x,const AF&y){
 AF z;
 z.c=fit(LQ(x.c)*y.c>>J);
 for(int j=0;j<5;j++)z.u[j]=fit((LQ(x.c)*y.u[j]+LQ(y.c)*x.u[j])>>J);
 LQ er=LQ(abs(x.c))*y.e+LQ(abs(y.c))*x.e+LQ(x.rad())*y.rad();
 z.e=fit((er>>J)+7);
 return z;
}
AF inv(const AF&x){
 I r=x.rad();if(x.c-r<1000)throw No{};
 AF a=x;a.c=0;
 R y=inv(en(x.c));
 AF z=AF(y)-a*AF(sq(y));
 z.e+=upper(sq(en(r))*sq(y)/en(x.c-r)).b;
 return z;
}
AF operator/(const AF&x,const AF&y){return x*inv(y);}
AF sq(const AF&x){return x*x;}
AF cb(const AF&x){return x*sq(x);}
AF pow4(const AF&x){return sq(sq(x));}
I norm(R x){return max(abs(x.a),abs(x.b));}
AF truequad(AF x){AF z=sq(x);return z;}
// Lift non-shifted s in [.87,.94], beta≥.995, x in [.30,.38], t<.35
struct AT{
 AF s,be,t,x,a,b,z,w,m,S,u,h,N0,mc;
 AF r,rz,n0,X,i,j,M,chi,G,Γ,k,Q,κ,WP,r1,Tl,nu,rho;
 AF tp,tau,d0,mu,H,A,L,C,E,B,T,D,Dx;
 AF fD,hp,fph,flp,fL,fH,hL,hH,plp,pl0,ph,eta,etar,yb,ys,Yz,Yx,phi;
 AF skew,p0,px,ps,F,Fz,Fx;
 AF gt,gp,gtod,wav,beta;
 AF Qt;
 bool left;
 bool prep(Test& zt){
   s=AF(zt.s,0);be=AF(zt.be,1);x=AF(zt.x,2);t=AF(zt.t,3);a=AF(zt.a,4);M=zt.M;
   if(!zt.proxy())return false;
   w=1-sq(t);u=x-cb(t);
   AF l=(x-.25)/.13;
   tau=l*(1+.35*(1-l));tp=(1.35-.70*l)/.13;
   AF z0=.93+.03*tau;
   z=.25+be*(z0-.25);
   S=(z-a*t)/a;
   // enclosure of m via implicit polynomial
   double w0=w.mid(),S0=S.mid(),u0=u.mid();
   double Y=zt.m.mid();
   for(int k=0;k<4;k++){
    double den=3*Y*Y*S0+u0-4*Y*w0;
    if(den<.25)return false;
    Y-=((Y*Y*Y-u0)*S0+Y*u0+w0*w0-2*Y*Y*w0)/den;
   }
   if(!(Y>.20&&Y<.79))return false;
   m=pt(Y);
   AF err=(cb(m)-u)*S+m*u+sq(w)-2*sq(m)*w;
   double dm=3*Y*Y*S0+u0-4*Y*w0;
   if(dm<.25)return false;
   for(int j=0;j<5;j++)m.u[j]=-llround(err.u[j]/dm);
   R mm=join(m.range(),zt.mfull);
   R mmder=3*sq(mm)*S.range()+u.range()-4*mm*w.range();
   if(mmder.a<100000)return false;
   AF d=(cb(m)-u)*S+m*u+sq(w)-2*sq(m)*w;
   m.e+=(en(norm(d.range()))/mmder).b;
   h=(w-sq(m))/(S-m);
   if(m.range().a<=R(.18).b||m.range().b>=R(.73).a||h.range().a<=0||h.range().b>=R(.18).a)return false;
   chi=m*h/a;
   AF dmh=m-h;
   // Pi=(z-a t)^2/w - etc via TD
   T=((z-a*t)*u/w-a*w)/chi;
   i=a-z*t;j=t*(t-x);
   // N upper, may be slightly negative locally for impossible extrapolations
   N0=M-2*sq(a)-sq(z-a*(t+m))/(w-sq(m));
   if(N0.range().b<0)throw 1;
   AF gcoef=.33*sq(AF(.73))/cb(AF(.55));
   G=gcoef*cb(m-.18);k=3*m/(m-.18);
   if(t.mid()<=.18){Γ=m/(m-t);gt=gp=gtod=0;}
   else{
    AF v=(1-.18/t)/(1-.18/m);
    Γ=.18/t*(1+v+sq(v))/(1-.18/m);
    gt=gcoef*cb(t-.18);gp=3*gcoef*sq(t-.18);gtod=gt/t;
   }
   Q=m*G;
   κ=G/(m*dmh);
   WP=G/sq(dmh)*(m+.36-3*h)/((m-.18)*dmh);
   r1=((.54-2*h)*m-.18*h)/(sq(m)*(m+.36-3*h));
   Tl=m-u/w;
   Qt=WP*sq(chi)*N0*T/(T+N0);
   nu=1.35*s-.366;rho=1.35*s/nu;
   r=sq(be)*(1+(.18+.4*be+.30*pow4(be))*(1-be));
   rz=(2.36*be+.66*sq(be)-1.6*cb(be)+(1.8-2.1*be)*pow4(be)*be)/(z0-.25);
   X=.09*tp*be;
   eta=.2*r*(1-r)*(1-.4*pow4(r)*r);
   etar=.2*((1-2*r)*(1-.4*pow4(r)*r)-2*pow4(r)*r*(1-r));
   AF xp=(be-.84)/.16,xb=.22*(1-be)*pow4(xp),xprime=.22*cb(xp)*(4*(1-be)/.16-xp);
   AF kick=be-.99+.05*(1-tau);
   yb=.10*tau*kick-(1-sq(tau))*xb;
   Yz=(.10*tau-(1-sq(tau))*xprime)/(z0-.25);
   Yx=tp*(.10*kick-.005*tau+2*tau*xb);
   AF dz=(z0-.25)*(1-be);
   F=-dz*(1.75+3*dz+tau*(.65-3*dz));
   Fz=2.4+(6*dz-.65)*(1-tau);
   Fx=-.09*tp*Fz-3*tp*dz*(.65-3*dz);
   p0=.30+.20*sq(pow4(s));
   ps=.10-1.60*pow4(s)*cb(s)*dz;
   px=-.03*p0*tp;
   skew=.053+.10*(s-.94)-p0*dz;
   phi=0;ys=0; 
   hp=-.155-.47*s;hH=-.35*(1-.25*s);
   fL=-.45-.12/s;hL=.195-.27875*s;
   ph=sq(AF(.67))+sq(AF(.35))*(1-.125*s);
   pl0=.128+s*(-.024+s*.1039);
   plp=.128-sq(AF(.155))-sq(AF(.22))+s*(-.048-.94*AF(.155)+.0908*s);
   return true;
 }
 AF extra,curw,curz,curd,curs,phys;
 int wbranch=-1;
 AF a1,b0,hh,f0,lt,ct,rt,om,deltaq,dr,fr,di;
 bool field(AF b,AF Df){
   AF d0=b*t*s/(1-b*s*t),delta=sq(s)-1+b*s*x,fix=z*x-a;
   AF AL=plp-d0*sq(hp)+Df;
   AF AH=-.35*hH*s*(.25-b*t)/(1-b*s*t);
   AF A0=r*AL+(1-r)*AH+r*(1-r)*(sq(AF(.45))+(1+d0)*sq(hp-hH))-eta+ys*yb;
   AF pl=pl0+Df;
   AF H0=r*pl+(1-r)*ph-eta+phi*yb-z*F-.035;
   if(t.mid()<=.30)H0=H0+.0043;
   AF N0=sq(rz)*(sq(fL)+(1+d0)*sq(hL));
   AF L0=rz*(pl-ph-etar-2*((.67-.45*r)*fL+(1+d0)*(hH+r*(hp-hH))*hL))+phi*Yz;
   A=A0+b*s*fix*(2*skew+s*ps);
   H=H0-skew*((sq(s)-1)*z+a*b*s);
   L=L0+2*skew*(sq(s)+b*s*x)+s*delta*ps+b*s*fix*p0;
   C=Fz-N0+delta*p0;
   E=-3*Yx*phi+X*L0-3*b*s*(skew*z+px*fix);
   D=2*X*N0+Fx+3*(b*s*skew+delta*px);
   Dx=-sq(X)*N0;
   if(wbranch>=0){
     AF bss=phys*s,dt=1+d0,den=s*(1-bss*x),we=curw,es=curs,el=curz/s,ed=3*curd/s;
     AF hh0=1.28-.35*s*(1-.125*s)+s*r*hL,hs=hH+r*(hp-hH),hz=rz*hL;
     AF cost=(2*hh0-we)*we/den,um=2*((hh0-we)/den+dt*hs),zi=2*we/den;
     A=A+es*(um-dt*es)+hs*zi-cost*(1-2*bss*x)/den;
     H=H+cost/s;um=um-2*dt*es;
     AF cf=zi+2*dt*es;
     L=L+el*um+hz*cf;
     E=E-ed*um+X*hz*cf-cost*3*bss/den;
     C=C+dt*el*(2*hz-el);
     D=D+2*dt*(hz*(ed-X*el)-el*ed);
     Dx=Dx-dt*ed*(2*X*hz+ed);
   }
   lt=L+chi*E;ct=C-chi*D+sq(chi)*Dx;rt=D-2*chi*Dx;
   if(ct.range().a<=R(.1).b)return false;
   om=-Dx+sq(rt)/(4*ct);
   di=j+chi*i;
   hh=H-nu*t*gt;
   b0=hh+nu*gtod;
   // Dual on Y and Z.
   a1=A+2*w*b0;
   B=4*t*w*b0-rho*nu*w*gt;
   extra=0;
   if(t.mid()>.18){
     AF I0=2*nu*gt/sq(t);
     AF Y=I0*(.06-.03/t),Z=I0*(.46+.415/t);
     AF AA=2*(w*Y+u*Z);
     AF const0=I0*(sq(AF(.06))*S+2*.06*.46*w+sq(AF(.46))*u+
       (sq(AF(.03))*(M/sq(a)-1)-2*.03*.415*S+sq(AF(.415))*w)/t);
     a1=a1+AA-const0;B=B+t*AA;extra=2*Z;
   }
   dr=w*(hh+w*nu*gp+2*sq(t)*b0)-om*sq(di)/.65;
   fr=3*hh+2*nu*gtod-om*sq(chi)*this->N0/.35;
   return (hh-nu*Q-(t.mid()<=.30?AF(.0043):AF(0))).range().a>0;
 }
 bool tryell(AF q0,AF q1,double lam,double el){
  if(!(lam>=0&&lam<=5&&el>=-2&&el<=2))return false;
  AF V=pt(lam),l0=pt(el),lambda=V*nu;
  AF e=(l0-lt)*rt/(2*ct)-E,le=l0+chi*e;
  AF e0=e;e=e+extra;
  if(le.range().a<0||e.range().a<0)return false;
  AF I2=T*sq(l0-chi*extra-chi*lambda*κ)+N0*sq(le);
  AF DQ=2*lambda*(le*((z-a*t)/w-a*r1)-e*Tl)+sq(lambda)*G/m*(2*sq(m)/w-1)-sq(e)/WP;
  AF J=2*Γ-sq(4*Γ+rho-V)/(4*(k+2*Γ));
  AF R0=4*a1-sq(l0-lt)/ct;
  AF R1=4*nu*(J-2*w);
  AF L0=l0*i+e0*di-B;
  AF L1=nu*t*(4*w-V);
  AF qd=nu*w*(1+2*sq(t));
  AF rr[2],ff[2],ii[2];
  for(int l=0;l<2;l++){
    AF q=l?q1:q0;
    AF aa=R0+R1*q,dd=dr-qd*q;
    ff[l]=fr-3*nu*q;
    if(ff[l].range().a<50||dd.range().a<1000)return false;
    rr[l]=aa-sq(L0+L1*q)/dd;
    ii[l]=I2+DQ*(Q-q);
    AF test=rr[l]*ff[l]-ii[l];
    if(debug)cerr<<" af l "<<l<<" n1 "<<test.range()<<" rr "<<rr[l].range()<<" ff "<<ff[l].range()<<" ii "<<ii[l].range()<<" DD "<<dd.range()<<" L0 "<<L0.range()<<" a1 "<<aa.range()<<"\n";
    if(test.range().a<100)return false;
  }
  return (rr[0]*ff[1]+rr[1]*ff[0]-ii[0]-ii[1]).range().a>=0;
 }
 bool prop(AF q0,AF q1){
  double q=.85*q0.mid()+.15*q1.mid(),n=nu.mid(),lt0=lt.mid(),ct0=ct.mid(),rt0=rt.mid(),ch=chi.mid();
  double D=dr.mid()-n*w.mid()*(1+2*t.mid()*t.mid())*q,F=fr.mid()-3*n*q;
  if(D<.0001||F<.0001)return false;
  auto score=[&](double v,double l){
    double e=(l-lt0)*rt0/(2*ct0)-E.mid(),le=l+ch*e,λ=n*v;
    double e0=e;e+=extra.mid();
    double I=T.mid()*pow(l-ch*extra.mid()-ch*λ*κ.mid(),2)+N0.mid()*le*le;
    double DQ=2*λ*(le*((z.mid()-a.mid()*t.mid())/w.mid()-a.mid()*r1.mid())-e*Tl.mid())+
       λ*λ*G.mid()/m.mid()*(2*pow(m.mid(),2)/w.mid()-1)-e*e/WP.mid();
    double JI=l*i.mid()+e0*di.mid()-B.mid()+q*n*t.mid()*(4*w.mid()-v);
    return (I+DQ*(Q.mid()-q))/F+JI*JI/D+pow(l-lt0,2)/ct0+q*n*pow(4*Γ.mid()+rho.mid()-v,2)/(k.mid()+2*Γ.mid());
  };
  double m0=score(0,0),m1=score(1,0),m2=score(0,1),h0=(score(1,1)-m1-m2+m0)/2;
  double ll=(m1+score(-1,0))/2-m0,ee=(m2+score(0,-1))/2-m0;
  double b1=(m0+ll-m1)/2,b2=(m0+ee-m2)/2,det=ll*ee-h0*h0;
  if(det<1e-8||ll<=0||ee<=0)return false;
  double lam=max(.02,min(4.,(ee*b1-h0*b2)/det));
  return tryell(q0,q1,lam,(b2-h0*lam)/ee);
 }
 bool pass(Test& zt){
   if(!prep(zt))return false;phys=AF(zt.b);
   if(zt.s.a<=R(.98).b){wbranch=-1;if(!factors(zt))return false;}
   if(zt.s.b<R(.98).a)return true;
   // beta >=.990, x >=.30, .98<=s<=1. Other arms >.001 and the support arm <=.000604.
   R e0=.085*zt.da,e2=.017*(.38-zt.x),e5=.034*(zt.s-.98),m=mn(e0,mn(e2,e5));
   if(e0.a<=m.b){
    wbranch=0;curw=.085*(.68+.03*tau)*(1-be);curz=-.085;curd=.085*.03*tp;curs=0;
    if(!factors(zt))return false;}
   if(e2.a<=m.b){
    wbranch=2;curw=.017*(.38-x);curz=0;curd=-.017;curs=0;
    if(!factors(zt))return false;}
   if(e5.a<=m.b){
    wbranch=5;curw=.034*(s-.98);curz=0;curd=0;curs=.034;
    if(!factors(zt))return false;}
   return true;
 }
 bool factors(Test& zt){
   for(int side=1;side>=0;--side){
    AF B_=side?upper(zt.b):lower(zt.b);
    for(int j=0;j<2;j++){
     AF Df=j?-.05384-.45*(B_-.22)-.047*(B_-a):AF(mx(-.073538+.05*(.24568-upper(zt.b)),-.07426+.24*(.24568-upper(zt.b))))+.055*(a-.11);
     if(!field(B_,Df))return false;
     if(!prop(Q,Q-Qt)){
      AF qm=Q-.5*Qt;
      if(!prop(Q,qm)||!prop(qm,Q-Qt))return false;
     }
    }
   }
   return true;
 }
};

long long countall=0,sk=0,maxct=5000000,cnt[8];
double step[5]={.016,.003,.008,.019,.040};
bool rec(Box box,int depth=0){
 Test test;
 ++countall;
 if(!test.setup(box)){++sk;return true;}
 bool hard=box[3].mid()<.35&&box[3].mid()>.065&&box[2].mid()>.30&&box[4].mid()<.222;
 if(hard&&box[0].b<=R(1).b&&box[1].a>=R(.990).a&&box[2].a>=R(.30).a&&box[3].hi()-box[3].lo()<.012&&box[4].hi()-box[4].lo()<.012&&box[2].hi()-box[2].lo()<.006){
  AT A;try{if(A.pass(test))return true;}catch(No const&){}catch(int){++sk;return true;}
 }
 test.bref=test.b;if(test.run())return true;
  int idx=0;double score=0;
 for(int k=0;k<5;k++){
  double W=box[k].hi()-box[k].lo();
  double ds=step[k];
  if(k==0&&box[0].mid()>1.3)ds*=2*box[0].mid();
  if(k==0&&box[0].mid()>1&&box[0].mid()<1.14)ds*=.7;
  if(k==2&&box[2].mid()>.38)ds=.020;
  if(k==3&&box[3].mid()<.30)ds*=2;
  if(k==3&&box[3].mid()>.55)ds*=.65;
  if(k==4&&box[3].mid()<.32)ds*=.65;
  if(box[0].mid()>1.14&&k==1)ds*=.6;
  if(box[3].mid()>.48&&k==3)ds*=.55;
  if(box[0].mid()>.95&&box[0].mid()<1.14&&k==1&&box[1].mid()>.97)ds*=.6;
  if(k==0&&box[0].mid()<.87)ds*=1.3;
  if(box[1].mid()>.985&&box[0].mid()<1&&box[3].mid()<.35){
    if(k==1)ds*=1.25;if(k==2)ds*=1.15; if(k==3)ds*=.28;if(k==4)ds*=.36;
  }
  double val=W/ds;
  if(val>score){idx=k;score=val;}
 }
 if(score<.0005||countall>maxct){
  cerr<<setprecision(11)<<"FAIL ct "<<countall<<" depth "<<depth<<" ";logb(box);debug=true;
  test.assess(false);test.assess(true);return false;
 }
 I mid=(box[idx].a+box[idx].b)/2;
 Box left=box;left[idx].b=mid;box[idx].a=mid;
 ++cnt[idx];
 return rec(box,depth+1)&&rec(left,depth+1);
}
int main(int argc,char**argv){
 if(argc<11){
  double s0[]={0,.20,.33,.50,.60,.70,.72,.73,.76,.77,.80,.84,.87,.90,.94,.966,.985,1,1.015,1.06,1.11,1.14,1.18,1.23,1.29,1.32,1.36,1.44,1.55,2.65,4,8,16,32,64,65};
  double b0[]={.56,.695,.72,.825,.84,.92,.94,.975,.990,.995,.998,1};
  double x0[]={.09,.218,.23,.25,.30,.36,.38,.58,.92,1};
  double t0[]={0,.18,.23,.27,.30,.35,.42,.48,.50,.53,.575,.62,.73,.83,.97};
  int SL=atoi(argv[1]),SR=atoi(argv[2]),BL=atoi(argv[3]),BR=atoi(argv[4]),XL=atoi(argv[5]),XR=atoi(argv[6]);maxct=atoll(argv[7]);
  for(int s=SL;s<SR;s++)for(int b=BL;b<BR;b++)for(int x=XL;x<XR;x++){
   countall=sk=0;int ok=1;debug=false;
   for(int t=0;t<8;t++){
    if(!rec({span(s0[s],s0[s+1]),span(b0[b],b0[b+1]),span(x0[x],x0[x+1]),span(t0[t],t0[t+1]),span(.11,.246)})){
      ok=0;break;
    }
   }
   cout<<s<<' '<<b<<' '<<x<<' '<<ok<<' '<<countall<<' '<<sk<<endl;
  }return 0;
 }
 
 if(argc<11)return 1;
 Box box;for(int k=0;k<5;k++)box[k]=span(atof(argv[1+2*k]),atof(argv[2+2*k]));
 if(argc>11)maxct=atoll(argv[11]);
 debug=(argc>12);
 if(argc>17)for(int j=0;j<5;j++)step[j]=atof(argv[13+j]);
 bool ans=rec(box);
 cerr<<(ans?"ok":"bad")<<" ct "<<countall<<" skip "<<sk<<" ";for(auto v:cnt)cerr<<v<<" ";cerr<<clock()*.000001<<"\n";
}
