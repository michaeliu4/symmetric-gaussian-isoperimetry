# Exact T147 audit. Requires sympy.
from sympy.polys.rings import ring
from sympy import QQ
from math import comb,lcm
from functools import lru_cache
from itertools import product
from fractions import Fraction as F
R,w=ring("w",QQ)
o=R(1)
def q(a):return QQ(F(str(a)).numerator,F(str(a)).denominator)
def row(*a):return tuple(map(q,a))
def polys(f):return R(f)
def raw(f):
 f=R(f);d=lcm(*(int(x.denominator) for x in f.values()))
 return d,[(i[0],int(d*c)) for i,c in f.items()]
@lru_cache(None)
def M(u,v,n):
 # coefficients of binomial homography of w^i
 d=lcm(int(u.denominator),int(v.denominator));l=int(u*d);r=int(v*d)
 P=[comb(n,k) for k in range(n+1)]
 L=[P]
 for i in range(n):
  B=[l*P[0]]
  for k in range(1,n+1):B.append(l*P[k]+r*P[k-1]-B[-1])
  P=B;L.append(P)
 return d**n,[[u*d**(n-i) for u in r] for i,r in enumerate(L)]
def bern(f,u,v,n=0):
 f=R(f);n=max(n,f.degree());d,cc=raw(f)
 U,Mx=M(u,v,n);p=[0]*(n+1)
 for i,c in cc:
  for j,r in enumerate(Mx[i]):p[j]+=r*c
 return min(F(x,comb(n,j)*d*U) for j,x in enumerate(p))
def range1(f,u,v,n=0):
 val=bern(f,u,v,n)
 return float(val)
rows=[
row(0,.7,1,0,.226,0,.72,.72,.90,.90),
row(.70,.90,.780,0,.113,.435,1.32,.86,1.085,1.005),
row(.90,.958,.701,0,.057,1.50,1.55,.90,1.105,1.04),
row(.958,1,.675,0,.021,1.50,1.8,.9,1.10,1.04),
row(.958,1,.675,.021,.034,1.50,1.8,.9,1.135,1.04),
row(.958,1,.675,.021,.034,2,1.8,.9,1.10,1.04),
row(0,.70,.425,0,0,0,1.2,.8,1.50,1.37),
row(.70,1,.425,0,0,0,1.65,.8,1.315,1.37)]
# s=0..1,1..l^10,l^10..2,2..4,4..infty; on s>=1 variable w=s^{-1/20}
L=q(1.0015); E=L**10
assert q(.99925)**2*L<1<q(.99926)**2*L
assert q(.9659)**20*2<1<q(.9660)**20*2
assert q(.9330)**20*4<1<q(.9331)**20*4
ranges=[(0,1),(.99925,1),(.9659,.99926),(.9330,.9660),(0,.9331)]
Wbounds={q(0):q(.1992),q(.7):q(.258),q(.9):q(.090),q(.958):q(.038),q(1):q(0)}
for r,g in Wbounds.items():
 c,d,h=row(.1,.83,2.4)
 # h*d*(c+d*sqrt r)*(1-sqrt r) >= g
 assert (g/(h*d)-c+d*r)<=0 or (g/(h*d)-c+d*r)**2<=(d-c)**2*r
def trial(stage,p,D):
 a,c,j,e=row(.905,.22,.57,.49)
 if stage==0:
  y=q(.083)+q(.043)*w+q(.054975)*w**2+D
  ps=y+q(.043)*w+q(.10995)*w**2
  us=-q(.14)-q(.47)*w
  fs=c; dfs=-q(.45)
  dus=q(.11)-q(.235)*w
  den=1-q(.10)*p*w;den1=o
  nu=w;v=o
 else:
  us=-a*q(.75)*w**35
  fs=c if stage==1 else j
  dfs=(fs-q(.67))-(fs-c)*E*w**20
  dus=a*w**35-(q(1.28)*w**20-q(.25) if stage<=2 else q(.78)*w**20)
  y=(1-a*a)*w**36+q(1.06)*(q(.75)*a)**2/q(1.7)*(w**36-w**70)+(fs**2+q(.0065))/q(1.8)*(1-w**36)-(fs**2-c**2)/q(1.8)*(L**18-1)*w**36+D*w**40
  ps=q(1.06)*us**2+fs**2+q(.0065)-q(.8)*y-q(.2)*D*w**40
  den=w**20-q(.10)*p if stage<4 else q(.60)*o
  den1=w**20 if stage<4 else q(.60)*w**20+q(.10)
  nu=o;v=w**40
 Y=q(.5289) if stage<=2 else q(.4489)+q(.16)*w**20
 Us=-q(.25) if stage<=2 else q(0)
 return y,ps,us,fs,dfs,dus,den,den1,nu,v,Y,Us
def radial(stage,r,p,Q,J,c,k,D,wt,low):
 y,ps,us,fs,dfs,dus,den,den1,nu,v,Y,Us=trial(stage,p,D)
 
 def adj(t):return t*den1 if stage<4 else (t*den1).exquo(w**20)
 H=r*y+(1-r)*Y-q(.024)+wt-nu*Q
 F=R(fs*r+q(.67)*(1-r))
 U=us*r+Us*(1-r)
 A=(ps-fs**2+(1-r)*(fs-q(.67))**2+H*k+nu*Q*J)*den+adj((1-r)*(us-Us)**2-us**2)
 B=(q(2)/q(.83))*((y-Y-2*F*dfs)*den-adj(2*U*dus))+2*H*c*den
 C=q(2.4)*den-r*(q(2)/q(.83))**2*(dfs**2*den+adj(dus**2))
 if low:
  ev=q(.408)*v
  A-=den*(ev*(q(.087)-(q(.070)*r if c==q(1.65) else 0)))
  return H,C,H*(4*A*C-B**2)-q(.061)*den*ev**2*C/3
 return H,C,4*A*C-B**2
def check():
 for idx,(l,u,p,q0,q1,J,c0,c1,k0,k1) in enumerate(rows):
  low=idx>=6
  Dlist=row(-.013,.004) if low else row(-.013,-.005)
  stats=[]
  for stage,(a,b_) in enumerate(ranges):
   
   a,b_=row(a,b_)
   c,k=(c0,k0) if stage<2 else (c1,k1)
   mn=[1e3]*3
   deg=[0]*3
   for r,Q,D in product([l,u],{q0,q1},Dlist):
    for wt in {Wbounds[r],q(.927)*(1-r)}:
     for j,f in enumerate(radial(stage,r,p,Q,J,c,k,D,wt,low)):
      m=range1(f,a,b_) if stage>0 else min(range1(f,a,q(.6)),range1(f,q(.6),b_))

      mn[j]=min(mn[j],m);deg[j]=max(deg[j],f.degree())
      assert m>0
   print(idx,stage,*[f'{v:.7g}' for v in mn],*deg,flush=True)
check()


def guards():
 z=q(.1)+q(.83)*w
 a=1-q(.26)*w*w; b=q(.780)-q(.36)*(w*w-q(.7)); c=q(.701)-q(.41)*(w*w-q(.9)); d=q(.675)-q(.44)*(w*w-q(.958))
 up=[a,b,c,d,q(.6)*o,d,q(.425)*o,q(.425)*o]
 ranges=[(0,.837),(.8366,.9487),(.94868,.97878),*((.97877,1),)*3,(0,.837),(.8366,1)]
 for i,(l,u,p,q0,q1,J,c0,c1,k0,k1) in enumerate(rows):
  t=up[i];v,W=row(*ranges[i])
  assert v**2<=l<=u<=W**2
  if i in (0,1,2,3):
   f=(z-q(.10)*t)**2-(q(1.32)-q(.10)**2)*(1-t**2)
   if i==0:f=f.exquo(w*w)
   print("t",i,range1(f,v,W))
  for c,k in sorted({(c0,k0),(c1,k1)}):
   X=q(.052) if i==7 else q(.20)*t
   f=3*(1-c*w*(z+X)/3)**2+(1+2*t*t)*(2*c*w*z-1-c*c*w*w*q(1.34)/3-k*w*w)
   if i==0:f=f.exquo(w*w)
   print("k",i,float(c),float(k),range1(f,v,W))
guards()
def geometry():
 t=w
 M=1+2*t**2;P=1-t**2;D=1-2*t**2+q(.1)*t
 # global F
 F=t*(t*(1-t*t)-q(.024))
 f=[q(.087)*M-2*t*F,q(.0285)*M-2*F**2, q(.052)*D-2*t*q(.93)*(q(.10)-t**3)]
 for p in f:print('F', [range1(p,*row(a,b)) for a,b in [(0,.25),(.25,.35),(.35,.425)]])
 A=t*(2*t*t+q(1.5345));B=-2*t*t*P-q(.017)*M*t;C=q(.017)*M*P
 u=t-q(.10)
 print('curve',range1((4*A*C-B**2).exquo(w),q(0),q(.3)),range1(2*A*u+B,q(.30),q(.425)),[range1(A*u**2+B*u+C,*row(a,b)) for a,b in [(.3,.36),(.36,.4),(.4,.425)]])
geometry()
def what():
 t=w;g=28*(w-q(.47))**4
 for h in row(.14,.26):
  D=h-t*g+(1-t*t)*112*(t-q(.47))**3
  B=(h-t*g)*t+g
  poly=2*D*B*(1-t*t)-(D*t+2*t*t*B)*(q(.804)*h+q(.0209))
  print(h,[range1(poly,*row(u,v)) for u,v in [(.47,.54),(.54,.55),(.55,.6),(.60,.656)]])
 for mode,p,Ds in [(0,q(.656),row(-.013,-.005)),(1,q(.425),row(-.013,.004))]:
  for stage,(l,u) in enumerate(ranges):
   ll,uu=row(l,u)
   for D in Ds:
    y,ps,us,fs,_,_,den,den1,nu,v,_,_=trial(stage,p,D)
    def adj(t):return t*den1 if stage<4 else (t*den1).exquo(w**20)
    H=y-q(.024)
    B=(ps-fs**2)*den-adj(us**2)
    if mode==0:
     f=B+(q(.804)*H+q(.0209)*nu)*den
     if stage==0:
      print('half',float(D),range1(B+q(.60)*H*den,q(0),q(.5)));ll=q(.5)
     print(stage,float(D),range1(H-q(.14)*nu,ll,uu),range1(q(.26)*nu-H,ll,uu),range1(f,ll,uu))
    else:
     e=q(.408)*v;f=(B+(q(1.20)*H-e*q(.087))*den)*H-q(.061)*e*e*den/12
     print(mode,stage,float(D),range1(f,ll,uu))
what()