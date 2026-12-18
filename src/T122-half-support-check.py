"""Exact Bernstein check for the dimension-independent T122 support floor."""
from fractions import Fraction as Q
from math import comb,prod
h=Q('2.72')
F=[Q(x,10**4) for x in [10000,15752,23761,4371,92546,-300604,699972,-949793,704845,-222823]]
Y=[(2*i+1)*a for i,a in enumerate(F)]
D=[a-(Y[i+1] if i+1<len(Y) else Q(0))/h**2 for i,a in enumerate(F)]
M=[h**(2*i)/prod(range(1,2*i+2,2)) for i in range(12)]+[Q(3,2)*h**24/prod(range(1,26,2))]
def coeff(A,j):
 return sum(A[i]*Q(comb(j,i),comb(30,i)) for i in range(min(j,len(A)-1)+1))
vals=[]
for j in range(31):
 f,y,d,m=[coeff(A,j) for A in (F,Y,D,M)]
 vals.append((f,y,d,4*y*d-(Q('.06454')*f+Q('1.12838')*m)**2))
mins=[min(x[i] for x in vals) for i in range(4)]
assert h*h/27<Q(1,3) and mins[0]>=1 and mins[1]>=1 and mins[2]>Q('.360') and mins[3]>Q('.00627')
assert mins[3]==Q(57406271083026180311,9144140625000000000000)
print('F, Y, D0 and determinant minimum:',*[float(x) for x in mins])
