
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from fractions import Fraction
from functools import lru_cache
R,b,x,z=ring('b,x,z',QQ)
def n(v): return QQ.convert(Fraction(str(v)))

from math import lcm
import numpy as np
@lru_cache(None)
def bern_mat(m,l,r):
    l=n(l);r=n(r)
    w=lcm(int(l.denominator),int(r.denominator)); L=int(w*l); H=int(w*r)
    c=[comb(m,i) for i in range(m+1)]
    t=lcm(*c); M=np.empty((m+1,m+1),dtype=object)
    v=c[:]
    for i in range(m+1):
        for j in range(m+1): M[j,i]=v[j]*(t//c[j])*w**(m-i)
        v2=[]
        for j in range(m+1):
            v2.append(v[j]*L+(v[j-1]*H-v2[-1] if j else 0))
        v=v2
    return M,t*w**m
def mini(F,m,ran):
    scale=lcm(*(int(a.denominator) for a in F.values()))
    M=np.zeros(tuple(d+1 for d in m),dtype=object)
    for k,a in F.items(): M[k]=int(a*scale)
    for i,d in enumerate(m):
        C,v=bern_mat(d,*ran[i])
        scale*=v
        L=np.moveaxis(M,i,0)
        N=C@L.reshape((d+1,-1))
        M=np.moveaxis(N.reshape(L.shape),0,i)
    return QQ(M.min(),scale)
dat={"L":[[[-165686000,-165686000,-161400055,-152825714,-140388188,-124818497,-107358228,-88861738,-70028739,-51388398,-33250846,-15779240,902535],[0,0,-1600,12768,102747,128969,372022,461906,510360,524933,569456,555742,532265],[210000,210000,221763,247663,267903,338491,318000,331437,348287,369362,343982,336515,321757]],[[-165686000,-165686000,-161402312,-152816981,-140435005,-124605945,-107307949,-88312277,-69550775,-50791596,-32567046,-15066194,1631062],[0,0,4309,-17933,402992,-317740,1298642,99284,877401,805724,815873,817539,779705],[210000,210000,218094,281323,57590,784126,-290256,738800,246314,350449,343198,324018,309871]],[[-165686000,-165686000,-161400906,-152808463,-140466632,-124252716,-107022422,-87403335,-68572575,-49604092,-31288794,-13730986,2975198],[0,0,646,-16800,518318,-473008,1696234,118881,1122124,1014278,1048450,1030225,979247],[210000,210000,220363,278986,57954,809838,-290307,766545,250502,357822,338998,324235,308174]]],"R":[[[8122815,408485415,857403144,1328757742,1807481931,2235639290,2643896834,2994946728,3318354730,3599628646],[4790385,4226937,1369708,6914613,-19023419,7358020,-17381542,1089144,-6824227,413],[2895813,2541621,2530227,-3604052,9233190,-9060273,6846189,-3531507,1996217,-247]],[[14679558,415413702,863110461,1333746316,1813107365,2199121664,2691534255,2951868411,3338291199,3595599298],[7017345,6109329,2684032,1288388,-38192462,92022442,-141389910,104138567,-59451066,10228772],[2788839,2449311,2224859,-727090,19964478,-61368794,80299749,-67232375,33625640,-6199261]],[[26776782,427725198,872520241,1340186973,1792449249,2245331068,2629655765,2995031444,3317106228,3598018810],[8813223,7589751,4322496,-4590089,6815170,-29398506,-1499102,-7327440,-10263320,4086900],[2773566,2388102,1579650,2523244,-7558717,8657034,-2752296,-2538764,3733212,-2476901]]]}
def bern(aa):
 m=len(aa)-1
 return sum(a*comb(m,i)*z**i*(1-z)**(m-i) for i,a in enumerate(aa))
def calc(flag):
 t=(x-n(.165))*QQ(200,27)
 D=dat['R' if flag else 'L']
 return sum(w*(bern(A[0])+10*b*bern(A[1])+100*b*b*bern(A[2])) for A,w in zip(D,[(1-t)**2,2*t*(1-t),t*t]))*QQ(1,900000000 if flag else 100000000)

for flag in [0,1]:
 g=calc(flag)
 F=g.diff(z);H=F.diff(z)

 if not flag:
  p=1+z*z
  R=b*p+2*x*z
  test=(4*p**2-n(.003408)*b*R)+x*x*(p*z*z*H+2*z*F)-(p**3*F.exquo(z)+b*x*(z*z-1)*p*F)-(p**2+b*R)*g
 else:
  y=1-z;v=1+z;p=v*v+y*y;R=b*p+2*x*v*y
  test=4*(v*p**2-n(.000852)*b*v*y*y*R)+x*x*(p*v**3*y*y*(y*y*H*QQ(1,4)-y*F*QQ(1,2))+v*v*y**5*F)-(p**3*y*QQ(1,2)+b*x*v*(v*v-y*y)*p*y*y*QQ(1,2))*F-v*(p*p+b*y*y*R)*g
 print(test.degrees())

 for nx,nd in [(2,4)]:
  mins=[]
  for j in range(nx):
   mids=[]
   for i in range(nd):
    bound=mini(test,[6,8,23],[(.065,.10),(n(.165)+n(.135)*j/nx,n(.165)+n(.135)*(j+1)/nx),(n(i)/nd,n(i+1)/nd)]);mids.append(float(bound))
   mins.append(mids)
  print(nx,nd,mins)

def ans(mode,B):
 e=n(.49); c=n(.22); l=n(1.0015); a=n(.905)
 s=z if mode==0 else z**10
 u=b*x
 du=1-u*s
 delta=s*s-1+u*s
 dm=n(.0001)-n(.140)*b+n(.210)*B
 dp=n(.00155)-n(.128)*b+n(.220)*B
 f=e+c*(s-1)+(n(.35)*(s-l**10) if mode==2 else 0)
 if mode==0:
  hh=(n(1.28)-n(.14)*s-n(.235)*s*s)**2
  p=s*s*(n(.083)+n(.043)*s+n(.054975)*s*s)
  K=s*s*((s*s-1)*dm+u*s*dp)
  Fb=(s*s-1)*(f*f-e*e+n(.1082)*B)+n(.98)*B*(f-e)
  D=(1+s)*((s-1)**2+u*u/4)
  T=z**0;Y=calc(0);M=z**0
 else:
  T=z**15;hh=a*a
  p=(1-a*a)*z**17+n(1.06)*(n(.75)*a)**2/n(1.7)*(z**17-1)+n(.3314)/n(1.8)*(z**35-z**17)-n(.2765)/n(1.8)*z**17*((z if mode==1 else l)**18-1)
  K=delta*dp
  Fb=(s*s-1)*(f*f-e*e+n(.1076)*B)+n(.9777)*B*(f-e)
  D=(1+s)*(s-1+u/2)**2
  M=(1+s)**9
  Y=sum(a0*b**i*x**j*(s-1)**k*(s+1)**(9-k) for (i,j,k),a0 in calc(1).items())
 val=Fb-K-n(.0065)*D-(0 if mode==0 else n(.02)*(s-1)**4)-n(.12)*(x-b)**2+n(.05375)*b*b*B
 return du*T*(Y+M*val)-delta*M*(du*p+hh)
for mode,I in [(0,[(0,.5),(.5,1)]),(1,[(1,1.0015)]),(2,[(1.0015,1.012),(1.012,1.032),(1.032,1.055)])]:
 for B in [b*b/2,b*b]:
  f=ans(mode,B)
  print(mode,f.degrees(),flush=True)
  print([float(mini(f,[6,5,20 if not mode else 175],[(.065,.10),(.165,.30),k])) for k in I],flush=True)
