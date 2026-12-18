import sympy as S
from fractions import Fraction as F
from math import comb,isqrt
q=S.Rational
x,z=S.symbols('x z')
def mobius(poly,cuts):
 p=S.Poly(poly,x);n=p.degree();out=[]
 for lo,hi in zip(cuts,cuts[1:]):
  v=S.Poly(S.cancel((1+z)**n*p.as_expr().subs(x,(lo+hi*z)/(1+z))),z)
  m=min(v.all_coeffs());assert m>0;out.append(m)
 return out
# R285/R287 paired covariance constants actually used by R296.
for k,al,t,cuts in [('0.60','.20','1.30',['0','.8','1.30']),('.72','.210','1.40',['0','.80','.87','.95','1.40'])]:
 k,al,t=map(q,[k,al,t]);p=16*k*(1+al*x)**2-(1+x)**4*(t-x)*(2+al*(t+x))
 print('paired covariance',t,list(map(float,mobius(p,list(map(q,cuts))))))
 assert ((1+t/3)**4*(t-t/3)*(2+q('.2581')*(t+t/3))/16)<k
# R298 positive-mean and two across-floor arms.
p=q('2.35')*(2*x)**2+(q('5.30')-(2+x)**2)*(2-x)**2
print('R298 positive mean',list(map(float,mobius(p,list(map(q,['0','.5','1','2']))))))
t=q('1.7');p=16*q('1.20')*(1+q('.206')*x)**2-(1+x)**4*(2*t+q('.220')*t*t-2*x-q('.206')*x*x)
print('R298 diagonal pairing',list(map(float,mobius(p,[0,q('.61')]))))
y=q('.61');p=16*q('1.20')*(1+q('.206')*y)*(1+q('.206')*x)-(1+y)**2*(1+x)**2*(2*t+q('.220')*t*t-y-x-q('.206')*y*x)
print('R298 constrained pairing',list(map(float,mobius(p,list(map(q,['.61','1.5','4.1']))))))
assert 2*t+q('.220')*t*t-y-q('4.1')-q('.206')*y*q('4.1')<0
assert 1-q('.61')-q('.61')**2>0 and (1-q('.61'))*(1+q('.61'))**2>1
for c,lam in [('.48','1.52'),('.54','1.45')]:assert max(q('2.35'),4*(1-q(c))*q('5.3')/q('4.3'))<=q('5.3')*(q(lam)-1)
# Integrated shape surcharge .075 at the wider k15 pressure.
p=q('.075')*q(27,4)*(1+3*x+2*x*x)-x**3+q('.179')*x**4
coeff=S.Poly(p.subs(x,x+q('3.25')),x)
assert coeff.nth(0)>q('1.77') and coeff.nth(4)>0
margin=coeff.nth(2)-coeff.nth(1)**2/(4*coeff.nth(0))-coeff.nth(3)**2/(4*coeff.nth(4))
assert margin>q('.009');print('k15 shape .075 margin',float(margin))
# R247 cap .86, with its original worse lower b,m. Improved current inputs
# increase L/U, so this one-variable polynomial certifies their transfer.
m,b,A,r=map(q,['.10362','.22','.86','.170'])
p=m*(1+x*x-b*x)*(A-x+r)**2-x*(1-b*x)*(A-x-r)**2
print('R247 .86 cap',list(map(float,mobius(p,list(map(q,['0','.32','.80']))))))

# R302 boot, reconstructed from G254 §1 with .300 replacing .345.
def f(x):return F(str(x))
def ceil(z):return F(int(z*10000)+1,10000)
def floor(z):return F(int(z*10000),10000)
def up2(z):return F(isqrt(int(z*10**8))+1,10000)
def up3(z):
 lo,hi=0,20000
 assert F(hi,10000)**3>z
 while hi-lo>1:
  mid=(lo+hi)//2
  if F(mid,10000)**3>z:hi=mid
  else:lo=mid
 return F(hi,10000)
P,l=f('.262'),f('.2591');y0,y1=f('.53'),f('.82');B=P*P*y1
L,T,c,g=f('1.8'),f('1.03'),f('1.90'),f('.39')
A=f('.33');C=f('1.915')/(f('12.8')*A);h=P*(f('.732')+f('.075')*f('1.1'))/(f('12.8')*A)
for i in range(10):
 g=max(g,floor(1/(2+(B+L*P*P)/(1-P*c))))
 L=min(L,ceil(T/(1-P*c)),ceil((1+c)*f('1.0151')/(f('1.0151')+l*f('.244')*c)*(f('.9854')-y0)))
 D=f('.300')+B
 if 2*y1>L:D=min(D,2*y1-1+B-l*l*y1*(2*y1-L))
 mu=min(1,ceil(up3((P*(T+y1))**2)/(1-B-P*P*L)))
 j=ceil((h+P*P*A*(f('6.4')/f('1.6725')-1)+B*(1-C/2)+(h+mu*P+C*B)**2/(4*C*(1-B/2)))/(1-C))
 T=ceil(f('.604')*D+j*L);c=ceil(P*y1+up2(T/g))
 if i in [0,3,6,9]:print('R302 boot',i+1,*map(float,[g,L,mu,j,T,c]))
assert g>=f('.466') and j<=f('.337') and c<f('1.17') and 1-B-P*P*L>f('.90')
