
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from fractions import Fraction
from functools import lru_cache
R,b,x,z=ring('b,x,z',QQ)
def n(v): return QQ.convert(Fraction(str(v)))
@lru_cache(None)
def wt(i,j,D,l,r):
 if r==None:return comb(i,j)*l**(i-j) if j<=i else 0
 return sum(comb(i,k)*l**(i-k)*(r-l)**k*QQ(comb(j,k),comb(D,k)) for k in range(min(i,j)+1))
def mini(F,m,ran):
 L=dict(F)
 for axis in reversed(range(3)):
  l,r=ran[axis]; y=m[axis]
  l=n(l);r=n(r) if r is not None else None
  G={}
  for key,v in L.items():
   i=key[axis];assert i<=y
   for j in range(y+1):
    a=wt(i,j,y,l,r)
    if a:
     k=key[:axis]+(j,)+key[axis+1:]
     G[k]=G.get(k,0)+v*a
  L=G
 return min(L.values()) if len(L)==(m[0]+1)*(m[1]+1)*(m[2]+1) else min(0,min(L.values()))

def vals(tc,L):
 w=1
 g=0
 for i,v in enumerate(tc):
  g+=n(v)*L[i]
 return g
l0=[-1.685546,2.643832,1.226495,-4.52633,3.048143,-.683371]
l1=[0,.747311,-3.101514,6,-4.50697,1.021301]
l2=[.095119,1.035438,-3.174031,6,-6,2.279919]
r0=[.012894,4.041715,1.62202,-2.093505]
r1=[.290699,-.117632,-2.521646,3.144798]
r2=[.532966,-.594489,-1.312654,.419858]
def val(t,v,w,up):
 c=[r0,r1,r2] if up else [l0,l1,l2]
 y=[v**i*w**(3-i) for i in range(4)] if up else [1]+[t**i for i in range(2,7)]
 return vals(c[0],y)+(x-n(.38))*vals(c[1],y)+b*vals(c[2],y)
for flag in [0,1]:
 g=val(z,z,1,flag)
 F=g.diff(z);H=F.diff(z)
 gt=val(1,0,1,flag)
 G00=val(0,1 if flag else 0,1,flag)
 m=(n(.295)*(x-b)**2+n(.93)*b*x-gt)
 k=(4 if flag else n(-1.678))-G00
 print('end',flag,float(mini(m,[2,2,0],[(0,.065),(.38,.50),(0,1)])),float(mini(k,[2,2,0],[(0,.065),(.38,.50),(0,1)])))
 if not flag:
  p=1+z*z
  R=b*p+2*x*z
  test=(4*p**2-n(.016)*b*R)+x*x*(p*z*z*H+2*z*F)-(p**3*F.exquo(z)+b*x*(z*z-1)*p*F)-(p**2+b*R)*g
 else:
  y=1-z;v=1+z;p=v*v+y*y;R=b*p+2*x*v*y
  test=4*(v*p**2-n(.004)*b*v*y*y*R)+x*x*(p*v**3*y*y*(y*y*H*QQ(1,4)-y*F*QQ(1,2))+v*v*y**5*F)-(p**3*y*QQ(1,2)+b*x*v*(v*v-y*y)*p*y*y*QQ(1,2))*F-v*(p*p+b*y*y*R)*g
 print(test.degrees())
 for nd in ([2] if flag else [8]):
  mids=[]
  for i in range(nd):
   bound=mini(test,[4,4,15],[(0,.065),(.38,.50),(str(i/nd),str((i+1)/nd))]);assert bound>n(.0072 if flag else .000136);mids.append(float(bound))
  print(nd,mids)
J=x*x*QQ(1,12)-7*x**6*QQ(1,360)
for c in [.295]:
 T=4*n(.527)*n(1.772)*(J-x**4*QQ(1,288)-n(.000013)-n(.0837)*b*b-n(.17)*b*(x-b))-n(c)*(x-b)**2
 print('secant',c,float(mini(T,[2,6,0],[(0,.065),(.38,.5),(0,1)])))
a,e,c,j,l=map(n,[.905,.49,.22,.57,1.0015])
d=l**10-1
u=b*x
for mode in (0,2,3,4,5):
 for flag in (1,2):
  B=b*b*QQ(flag,2)
  Dm=n(.0001)-n(.140)*b+n(.210)*B;Dp=n(.00155)-n(.128)*b+n(.220)*B
  s=z if mode<2 else z**10
  T0=-(n(.1)+(0 if mode==4 else n(.12) if mode==5 else n(.36))*b*s**3)*(x-n(.066))**2
  f=e+c*(s-1)
  if mode<2:
   h=a+n(.14)*(1-s)+n(.235)*(1-s*s)
   p=s*s*(n(.083)+n(.043)*s+n(.054975)*s*s)
   FF=(s*s-1)*(f*f-e*e+n(.1081)*B)+n(.98)*B*(f-e)
   dd=s*s*((s*s-1)*Dm+u*s*Dp)
   aa=(s*s-1)*(h*h*(1+u*s)+p)+u*s*(h*h*(1+u*s+n(1.352)*u*u*s*s)+p)
   w=(s-1)**2+u*u*QQ(1,4)
   H=T0+FF-dd-aa-n(.0062)*(1+s)*w+val(s,s,1,False)
   m=(5,5,15) if mode==0 else (8,9,11)
   cuts=[(0,.25),(.25,.5),(.5,.75),(.75,1)] if mode==0 else [(.75,1)]
  else:
   if mode>=3:f+=(j-c)*(s-1-d)
   hh=a*a
   p=(1-a*a)*z**17+n(1.06)*(n(.75)*a)**2/n(1.7)*(z**17-1)+(j*j+n(.0065))/n(1.8)*(z**35-z**17)-(j*j-c*c)/n(1.8)*z**17*((z if mode==2 else l)**18-1)
   FF=(s*s-1)*(f*f-e*e+n(.1077)*B)+n(.979)*B*(f-e)
   dd=(s*s-1+u*s)*Dp
   aa=(s*s-1+u*s)*(hh*(1+u*s+n(1.352)*u*u*s*s)+p)
   w=(s-1+u*QQ(1,2))**2
   H=((T0+FF-dd-n(.0062)*(1+s)*w-n(.02)*(s-1)**4)*z**15-aa)*(s+1)**3+val(s,s-1,s+1,True)*z**15
   m=(4,4,85)
   cuts={2:[(1,1.0015)],3:[(1.0015,1.02),(1.07,None)],4:[(1.02,1.04),(1.04,1.06)],5:[(1.06,1.07)]}[mode]
  bounds=[mini(H,m,[(0,.065),(.38,.5),cut]) for cut in cuts]
  assert min(bounds)>n(.00104)
  print(mode,flag,H.degrees(),list(map(float,bounds)),flush=True)
