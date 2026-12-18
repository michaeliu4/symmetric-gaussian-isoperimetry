from fractions import Fraction as f
from math import factorial,isqrt
from functools import reduce
def rt(x,up):
 d=10**20
 return f(isqrt(int(x*d*d))+int(up),d)
def M(i,p,up):
 if i>=2:return (i-1)*M(i-2,p,up)/(2*p)
 if i:return 1/(2*p)
 return rt(f(314159265358979+up,10**14)/p,up)/2
def mul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def add(*v):
 out=[0]*max(map(len,v))
 for a in v:
  for i,x in enumerate(a):out[i]+=x
 return out
def powp(v,n):return reduce(mul,[v]*n,[f(1)])
def Tay(v,n):return add(*(mul([f(1,factorial(i))],powp(v,i)) for i in range(n+1)))

def upper(x,b0,A,j,n,phi):
 b=f('.26824');q=1-(b*x)
 p=(2-b0*A+2*b*x/3)/2
 T=mul(Tay([0,0,0,0,-x*x/12],2),Tay([0,-b,0,-x/3],n))
 x=A
 V=mul(T,[0,0,0,q/3,q*x/18,-q*x*x*phi/3,q*x**3/(3*96)] if j==3 else [0,0,f(1,2),x/3,x*x/24])
 if j==5: V=mul(T,[0]*5+[q*q/6,q*q*x/36,-q*q*x*x*phi/6,q*q*x**3/(6*96)])
 return sum(v*M(i,p,int(v>=0)) for i,v in enumerate(V))

for j in [2,3,5]:print(j,float(upper(f('.2491'),f('.2689'),f('.24945'),j,10,f(1,30))))

from math import comb
def bern(P,a,b):
 n=len(P)-1
 V=add(*(mul([v],powp([a,b-a],i)) for i,v in enumerate(P)))
 return min(sum(V[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))

b=f('.2689')
def boundsx(k,p=f('1.22'),deg=3):
 T=[[f(0),-b,p-1],[0,f(2,3) if k==2 else f(1,6),b/6,-f(1,3)],[0,0,-f(5,36) if k==2 else -f(7,120),-b/36,-f(1,12)],[0,0,0,0,0,-f(1,108)],[0]*6+[-f(1,2592)]]
 def mul2(u,v):
   w=[[0] for _ in range(len(u)+len(v)-1)]
   for i,P in enumerate(u):
    for j,Q in enumerate(v):w[i+j]=add(w[i+j],mul(P,Q))
   return w
 z=[[f(1)]]
 for i in range(deg,0,-1):
   z=[[x/i for x in row] for row in mul2(z,T)]
   z[0][0]+=1
 v=[sum(t*M(k+i,p,t<0) for i,t in enumerate(row)) for row in z]
 v=mul([f(1,{2:2,3:3,5:6}[k])],mul(v,powp([1,-b],{2:0,3:1,5:2}[k])))
 return v
for rho in ['1.28']:
 for de in [3]:
    v2,v3,v5=[boundsx(i,f(rho),de) for i in [2,3,5]]
    v=add(v3,mul([f('.26824')],v2))
    print(rho,de,*[round(float(bern(q,f('.2491'),f('.2608'))),9) for q in (v2,add(v3,[0,f('.090')]),add(v,[0,f('.09')]))],float(bern(v5,f('.2491'),f('.24945'))))

from sympy import Rational as r, symbols, Poly, binomial as bn
s=symbols('s')
E,H,d,m,T,B,J,b,C=map(r,("1.22",".003",".25",".962",".967",".24945","1.311",".2689","1.9"))
k=r(".2491")*m**3/(1-r(".2491")*r(".26824"))+(s+m)*(s*d-B)
A=J*s*(1-r(".293")*s/b)
M=(k*m-r(".005")*r(".003")+H)*E-k*k/4
poly=C*(m-s)**2*4*(r("2.2")-s)*M-(H+E*T*T)*s**2*A*(r(".027")*4*(r("2.2")-s)+A)
def bern(P,a,b):
 P=Poly(P.subs(s,r(a)+(r(b)-r(a))*s),s)
 d=P.degree()
 print(d,float(min(sum(P.nth(j)*bn(i,j)/bn(d,j) for j in range(i+1)) for i in range(d+1))))
print("kmin",float(k.subs(s,0)-(B-d*m)**2))
for a,b in zip("0 .3 .6 .8 .88".split(),".3 .6 .8 .88 .918".split()):bern(poly,a,b)
