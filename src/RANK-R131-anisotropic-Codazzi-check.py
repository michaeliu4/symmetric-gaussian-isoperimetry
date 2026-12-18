from fractions import Fraction as F
from math import comb
def scalar(m,c,g):
  def add(*P):
    z={}
    for a in P:
      for k,v in a.items():z[k]=z.get(k,0)+v
    return {k:v for k,v in z.items() if v}
  def scale(a,p): return {k:v*a for k,v in p.items()}
  def mul(p,q,*a):
    z=add(*[{(i+k,j+l):v*w for (i,j),v in p.items()}for(k,l),w in q.items()])
    return mul(z,*a)if a else z
  def const(x):return {(0,0):F(x)}
  r={(1,0):m};o=const(1);wr={(0,1):1}
  rr=add(o,scale(-1,r));z=add(mul(r,r),scale(m,mul(rr,wr)))
  A=add(o,scale(-7*c,z),scale(24*c,r))
  B=add(const(3),scale(-21*c,z),scale(16*c,r))
  C=add(B,const(40*c*m))
  D=add(const(F(9,2)-g/16),scale(F(77,2)*c,z))
  R=add(const(3),scale(28*c,r));M=3+28*c*m
  P=add(mul(A,B,C,D),scale(-1,mul(r,R,R,B,C)),scale(-9,mul(rr,add(o,scale(-1,wr)),A,C)),scale(-M*M,mul(rr,wr,A,B)))
  J=max(i for i,j in P);K=max(j for i,j in P)
  arr=[[sum(v*F(comb(x,i)*comb(y,j),comb(J,i)*comb(K,j)) for (i,j),v in P.items())for y in range(K+1)] for x in range(J+1)]
  assert J==8 and K==4 and min(map(min,arr))>0
  print(m,c,g,min(map(min,arr)))
for m,c,g in [(".1",".3","21.8"),(".15",".38","21.8"),(".16",".4","21.9")]:scalar(F(m),F(c),F(g))

