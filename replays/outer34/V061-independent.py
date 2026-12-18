# Exact native FLINT ring execution; unchanged Bernstein and sign checks.
"""Independent reconstruction of V061 from Q in V060, no archived replay code.
Exact rational polynomial ring; all sign decisions use integers.
"""
from flint_ring import ring
from flint_ring import QQ
from fractions import Fraction as F
from math import factorial,lcm
Rx,x=ring('x',QQ)
def q(v):
 f=F(str(v));return QQ(f.numerator,f.denominator)
R=q('2.044179603970080832725097017466');h=q('1.65');tau=q('.04');N=60
p=R**3/16;beta=R-3/R
phis=list(map(q,['.73','-.43','-.15','.41','-.235','.045']))
C=phis[0]*3/(R+2)/p
Yrows=[[28794775237,3818998931,-31010606120,-20392996229,14546197847,-77730750024,188934114924,381951262943,-1470173231952,1752885250163,-1030234985568,304883698677,-36389574436],[28908248229,3181330002,-32871822708,-14683426980,33565692422,-130081099303,178433532135,582314013838,-1864514638752,2176727578696,-1297068176690,395293035103,-49008697342]]
Erows=[[382347981,5844115875,2792964184,-5985432077,5736060225,2639729448,154833777494,-944974759119,2080562648044,-2384315161885,1578962022740,-610422277012,128092243806,-11271159243],[291756798,5829963894,4696397521,-7234877603,-18134645893,43649932185,240231354946,-1375647329134,2891975922595,-3286045459774,2206561535894,-876925808250,190855902924,-17525549650]]
vrows=[[1992214041,20591594366,30193484992,30320313274],[2288119680,28768364357,1526593564,47592096535]]
T=[[factorial(i)//factorial(i-j)*factorial(N-j) for j in range(i+1)] for i in range(N+1)]
def bern(p):
 assert p.degree()<=N
 d,a=p.clear_denoms();a=[int(a.get((j,),0)) for j in range(N+1)]
 return int(d)*factorial(N),[sum(a[j]*z for j,z in enumerate(row)) for row in T]
def check(idx):
 b0,b1,M=map(q,[['.57659','.615','8.80001'],['.615','.638','8.00001']][idx]);delta=(b1-b0)**2/4
 Yc=[QQ(0)]+[QQ(c,10**11) for c in Yrows[idx]];Ec=[QQ(c,10**11) for c in Erows[idx]]
 vc=[QQ(0)]*14
 for j,v in enumerate(vrows[idx],1):vc[2*j]=QQ(v,10**11)
 k=Yc[1]*3/(R+2)/p
 assert 0<k<q('.41')
 cells=[(R,h,R,1),(R,q('2.5'),R,1)]
 for y,seed in enumerate([89755598623214853,2710384225924941,30109648983107,123051253486,185000077,102321,21],3):
  a=max(h,q(y)-QQ(1,2));b=min(M,q(y)+QQ(1,2))
  if a<b:cells.append((a,b,q(y),QQ(seed,10**18)))
 cnt=zero=discnum=0;mins=[1.0]*6
 for a,b,y,seed in cells:
  r=a+(b-a)*x;t=r*r;D=(r+2)/3;J=D**14;mr=(r+h)/2
  def der(v):return v.diff(x)/(b-a)
  def field(cs):
   g=sum(c*(r-R)**j*D**(13-j) for j,c in enumerate(cs));return D*g,D*der(g)-QQ(13,3)*g
  Y,Yp=field(Yc);E,Ep=field(Ec);v,vp=field(vc)
  phi=sum(c*(r-R)**(j+1)*D**(5-j) for j,c in enumerate(phis));phip=D*der(phi)-2*phi
  gs=[seed,-y*seed]
  for j in range(2,20):gs.append((-y*gs[-1]-gs[-2])/j)
  gp=sum(c*(r-y)**j for j,c in enumerate(gs));err=q('1e-13')*(r-R)**2 if y==R else q('1e-14')
  for gg in [gp-err,gp+err]:
   L=t*t*gg/16;W=(1+R*R/2-(1+t/2)*gg)/8
   for bp in [b0,b1]:
    dp=beta+k*(bp-beta)
    for K,ell in [(QQ(0),QQ(1,2)),(QQ(1,12),QQ(5,12)),(QQ(1,4),QQ(1,3)),(QQ(1),QQ(1,3))]:
     for omega in [QQ(0),q('.0106')]:
      c0=t*(Y-r*Yp)+r*t*(E-r*Ep)-r*t*E-K*bp*t*t*E+t*J*(L-q('.00002')*((r-R)**2+t))
      c1=-bp*t*Y-r*bp*t*E-t*(E-r*Ep)+K*t*t*E+t*J*(dp*W-p)+t*tau*(16*phi*D**8*(W-omega)+J*(-8*W**2+16*omega*C*W))
      c2=(t-4)*Y+r*Yp+r*((t-4)*E+r*Ep)+bp*t*E+r*E+K*bp*t*E+q('.00002')*t*J
      c3=-((t-4)*E+r*Ep)-K*t*E
      av=t*L*v;gv=-r*vp*L*K
      c0+=bp*av-t*gv*bp;c1+=(ell*(bp*bp-delta)-1)*av+t*gv;c2+=-2*ell*bp*av+gv*bp;c3+=ell*av-gv
      for pole in [True,False]:
       H=r if pole else h
       gc=tau*(r**3 if pole else t*t/h)*phip**2
       cc=[mr*c0-gc*t*(H+mr),mr*c1+gc*t,mr*c2+gc*(H+mr),mr*c3-gc]
       val=lambda u:sum(c*u**j for j,c in enumerate(cc))
       dd=mr-H
       a0=val(H);a1=dd*(cc[1]+2*H*cc[2]+3*H*H*cc[3]);a2=dd**2*(cc[2]+3*H*cc[3]);a3=dd**3*cc[3]
       vals=[bern(z) for z in [a0,3*a0+a1,3*a0+2*a1+a2,a0+a1+a2+a3]]
       dn,base=bern(t*J*mr);dn0=lcm(*(d for d,vv in vals))
       for i,(aa,bb,cc0,ee) in enumerate(zip(*[[z*(dn0//d) for z in vv] for d,vv in vals])):
        cnt+=1;den=base[i]*dn0;assert den>0
        if a==R and pole and i<2:
         assert aa==0 and bb>0 and ee>0,(idx,a,b,bp,K,omega,i,'zero')
         assert cc0>=0 or 4*bb*ee>cc0*cc0
         zero+=1
        else:
         assert aa>0 and ee>0,(idx,a,b,bp,K,omega,i,'endpoint')
         mins[0]=min(mins[0],aa*dn/den);mins[1]=min(mins[1],ee*dn/den)
         if bb<0 or cc0<0:
          disc=4*aa*cc0**3+4*bb**3*ee+27*aa*aa*ee*ee-bb*bb*cc0*cc0-18*aa*bb*cc0*ee
          assert disc>0,(idx,a,b,bp,K,omega,i,'discriminant');discnum+=1
          mins[2]=min(mins[2],disc*dn**4/den**4)
  print('cell',idx+1,float(a),float(b),'count',cnt,flush=True)
 print('V061 row',idx+1,'PASS',cnt,'zeros',zero,'discriminants',discnum,'minima',mins[:3],flush=True)
for i in range(2):check(i)
