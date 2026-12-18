from fractions import Fraction as F
from math import comb,factorial as fac
def inward(j,i,delta,low,high):
 # Lower P0 and exp by replacing sqrt(j) with low and 1/sqrt(j) with high
 Z=F('1.30'); total=F(0)
 for m in range(13):
  for t in range(m+1):
   for a in range(j+1):
    c=F(comb(m,t),fac(m))*low**(m-t)*F(-1,2)**t*comb(j,a)*(-high)**a
    total+=c*sum(delta**n*Z**(5+2*i+n+m+t+a)/(5+2*i+n+m+t+a) for n in range(41))
 return total*4*F('.489')*(F('.145') if j==2 else F('.17'))/2**i
for j,a,l,h in [(2,'.60','1.41421','.70711'),(3,'.49','1.73205','.57736')]:
 print(j,[float(inward(j,i,F(a),F(l),F(h))) for i in range(2)])
def M(k,z,r):
 z=F(z)
 return sum((-1)**m*z**(k+1+2*m)/(fac(m)*(k+1+2*m)) for m in range(r+1))
for k in [4,5,6]:print(k,float(M(k,3,65)),float(M(k,3,64)))
print('left',float(4*F('.489')*F('.145')*M(4,'1.55',25)))
