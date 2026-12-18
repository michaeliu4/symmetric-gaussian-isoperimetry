from fractions import Fraction as F
from math import isqrt,comb,prod
from functools import cache
I=[F(z) for z in ['1.330','2.0115','2.864','3.631','4.1314']]
H=[F(z) for z in ['0','.85','1.83','2.66','3.18']]
C=[F('.5')]+[(I[j]-I[j-1])/(H[j]-H[j-1]) for j in range(1,5)]+[F(1)]
assert all(a<b for a,b in zip(C,C[1:]))
def up(z):
 m=10**9
 return F(1+isqrt(z.numerator*m*m//z.denominator),m)
@cache
def moment(n):
 m=[]
 for i,(a,b) in enumerate(zip(C,C[1:])):
  h=H[i]/(a+b)
  j0=I[i]-h*a*b
  for p in [F('.04'),F('.0484')]:
   def f(z,j): return j0-h*z+(p*b if j==0 else 2*j*p*z)
   z0=(a*a+b*b)/2
   # weighted AM-GM upper
   if i==0:z0=b*b
   H0=prod(f(z0,j) for j in range(n))/prod(1-F('.0484')/(8*j) for j in range(1,n))
   scale=sum(((2*j*p if j else 0)-h)/f(z0,j) for j in range(n))/n
   for z in (a*a,b*b):
    # direct endpoints for flat m when no coupled losses
    if i==0:
     A=prod(f(z,j) for j in range(n))/prod(1-F('.0484')/(8*j) for j in range(1,n))
    else:A=H0*(1+scale*(z-z0))**n
    m.append((A/(p*z*p), A/p))
 return tuple(map(max,zip(*m)))
def times(n,r,k):
 return F(k**k*(n-k)**(n-k),n**n)/r**(2*(n-k))
def tilt(d,a,c,r):
 # H=2(1-f)^2-(1-f-(1+x)f')^2−1
 from fractions import Fraction as F
 p=[1,-d,-a,F(0),-c]
 v=[(i+1)*(p[i]+(p[i+1] if i<4 else 0)) for i in range(5)]
 A=[sum(2*p[i]*p[j]-v[i]*v[j] for i in range(5) for j in range(5) if i+j==k) for k in range(9)]
 out=[]
 for lo,hi in [(F(0),(r-1)/3),((r-1)/3,2*(r-1)/3),(2*(r-1)/3,r-1)]:
  B=[sum(A[j]*comb(j,k)*lo**(j-k)*(hi-lo)**k for j in range(k,9)) for k in range(9)]
  out.append(min(sum(B[k]*F(comb(j,k),comb(8,k)) for k in range(j+1)) for j in range(9)))
 return min(min(out)-1, 2*d-d*d)
def check(lo,hi,r,n,d,a,c,rho):
 k=d+a*(r-1)+c*(r-1)**3;D=d+2*a*(r-1)+4*c*(r-1)**3
 t=tilt(d,a,c,r)
 m0,m1=moment(n)
 A=m0*times(n,r,2)/lo
 U=m1*times(n,r,1)/lo
 V=m1*times(n,r,2)/lo
 def sec(z):
  return z*z/2+z*(D-k)*(r-1)/r*U+((D-k+z)**2-z**2)/(4*r*r)*V
 tail=D*D/2*A
 J=1+rho;g=F('.22')
 c0=min(F('.70'),g+up(J*hi/F('.48')))
 alpha=g*c0; beta=min(F('.154'),alpha+g*g*rho*hi/F('.48'));G=alpha*J
 dc=G+F('.034')*rho
 S=(dc+up(3*beta*(J-G)/2))/F('3.41421356')
 Q=alpha*sec(k)+(d+k)*S+2*up(sec((k-d)/2)*G)
 R=t-tail-Q
 assert 3*up(3*beta*(J-G)/2)<3 and dc<F(".30")
 assert t<2*d+d*d and F("1.5")*beta<4*(1-alpha)
 assert 0<k<D and R>rho+F(".0006")
 print(*['%.7f'%float(v) for v in (lo,hi,t,A,U,V,tail,Q,R)])
rows='''
.03 .10 1.67 25 .193 .032 .101 .223
.01 .03 1.71 26 .184 .0325 .083 .234
.003 .01 1.75 28 .177 .030 .071 .237
.001 .003 1.79 29 .171 .027 .062 .237
.0003 .001 1.83 30 .165 .025 .052 .234
.0001 .0003 1.87 31 .160 .022 .045 .230
.00003 .0001 1.91 33 .155 .021 .040 .225
.00001 .00003 1.95 35 .150 .019 .034 .221
.000001 .00001 2.01 37 .143 .0175 .027 .211
'''
for line in rows.strip().splitlines():
 l,u,r,n,d,a,c,rho=line.split()
 check(F(l),F(u),F(r),int(n),F(d),F(a),F(c),F(rho))
