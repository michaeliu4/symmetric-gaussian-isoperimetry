if not __debug__:raise RuntimeError("Use Python without -O")
from fractions import Fraction as Fr
from math import factorial,isqrt

def q0(a):
    return Fr(str(a))

def atan(n):
    return sum(Fr((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(35))
p0=16*atan(5)-4*atan(239)
p1=p0-Fr(1,10**44)
p2=p0+Fr(1,10**44)
def sq(x):
    y=isqrt((10**110*x.numerator)//x.denominator)
    return Fr(y,10**55),Fr(y+1,10**55)
c0,c1=sq(2/p2)[0],sq(2/p1)[1]
def chi(n,x,N=210):
    z=-x*x/2
    terms=[Fr(1)]
    for k in range(1,N+2):terms.append(terms[-1]*z/k)
    out=[]
    for j,c in ((N+1,c0),(N,c1)):
        t=Fr(1,2) if n==4 else c/3
        F=t*x**n*sum(v/(n+2*i) for i,v in enumerate(terms[:j+1]))
        out.append((t*sum(terms[:j+1]),F))
    return out
R=q0("2.266449363199976077080786644676")
eps=Fr(1,10**36)
for idx in [0,1]:
 r=R+Fr(idx,10**30)
 a=q0("2.012212569191499423758474634924940531")+Fr(idx,10**30)
 ar=chi(5,r,58); lo=chi(4,a-eps,58);hi=chi(4,a+eps,58)
 assert lo[1][1]<ar[0][1]<ar[1][1]<hi[0][1]
 if idx==0:assert ar[1][0]*r**4-hi[0][0]*(a+eps)**3<Fr(-44,10**34)
 else:assert ar[0][0]*r**4-lo[1][0]*(a-eps)**3>Fr(61,10**34)
for t,mass,b0,p in [("2.01317979659696893",.6011051,.523,.5377039),("2.02296882089260097",.6063551,.540,.5349136),("2.03279821404159063",.6115989,.557,.5320374)]:
 l=q0(t)-Fr(1,10**16);u=q0(t)+Fr(1,10**16)
 lo=chi(4,l,58);hi=chi(4,u,58)
 assert lo[1][1]<q0(mass)<hi[0][1]
 assert lo[1][0]*l**3<q0(p)
 assert q0(b0)-Fr(1,10**6)<l-3/l<u-3/u<q0(b0)
rlo,rhi=chi(5,R,58)
for y,line in enumerate(["353086731312203539905683619 -14714490866919423413439401 359939776754587013003761336 45058404864721976739416886","28983123853879151204781843 28482284094172275901671824 29545656079586714504015685 89093584205022763873223991","875214503792134177371489 38509671361316409943264472 892201505099235678493830 99315592607757956900093935","9722754892846276607839 39167379936506629637256438 9911463431561984719388 99986066620881437382610522","39734676999270923397 39180954859430023939129743 40505885665488569913 99999905018910013749206775","59738670721008387 39181047814435068907187031 60898136055763956 99999999778074822248242035","33040525069198 39181048031957700197403221 33681807223579 99999999999819341094070130"],2):
 aa,ww,bb,ff=map(int,line.split())
 for g,F in chi(5,Fr(y)):
  assert abs(g*10**28-bb)<1 and abs(F*10**26-ff)<1
  for sr,sf in [rlo,rhi]:
   assert abs(g/(50*sr)*10**28-aa)<1
   assert abs((F-sf)/(50*sr)*10**26-ww)<1
print("anchor and seed check PASS")
