from math import comb
from fractions import Fraction as F
def q(x):return F(str(x))
def root(x):return {0:q(1),q(.6):q(.8),q(.75):q(.66),q(.8):q(.6),1:q(0)}[x]
def bern(l,h,j):
 return [sum(F(comb(i,d)*comb(k,d),comb(8,d))*l**(k-d)*(h-l)**d for d in range(min(i,k)+1)) for k in range(9) for i in [j]]
def signs(cuts):
 print('cuts',cuts)
 for lo,hi in zip(cuts,cuts[1:]):
  l,h=map(q,[lo,hi]); L,H=map(root,[l,h]);m=[F(1000)]*3
  B=[bern(l,h,j) for j in range(9)]
  for i in range(10):
   a,b=(9-i)*L,i*H;w=(a+b)/9
   t=[(a*x+b*y)/(a+b or 1) for x,y in zip(B[min(i,8)],B[max(i-1,0)])]
   v=[((9-i)*x+i*y)/9 for x,y in zip(B[min(i,8)],B[max(i-1,0)])]
   for k in [F(0),q(1.20)]:
    for U in [q(1.414)-q(.236)*k,q(1.415)-q(.1)*k]:
     for T in [q(.707)*U-q(.073)+q(.041)*k,q(.733)*U+q(.073)+q(.049)*k]:
      Z=k/6
      A=-U*(6*t[1]-35*t[3]+35*t[5])-4*Z*(30*t[4]-104*t[6]+80*t[8])
      D=-2*T+3*U*t[1]+6*Z*t[4]
      N=2*T*(4*v[3]-3*v[1])-U*(2-19*v[2]+20*v[4])-Z*(20*v[3]-94*v[5]+80*v[7])
      if not w: assert N<0; continue
      X=q(6.5)*t[2]-A
      W=q(4.5)*t[2]-D
      Y=q(5.5)*t[2]-N/w
      if lo>0 or i>0:m[0]=min(m[0],X)
      else:assert not X 
      m[1]=min(m[1],W)
      if Y<0:m[2]=min(m[2],4*X*W-Y*Y)
  assert min(m)>0
  print(float(l), float(h), *(float(v) for v in m))
signs([0,.6,.75,.80,1])
