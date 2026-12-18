"""Exact rational repair of missing T269a, using T269 §2 alone."""
from fractions import Fraction as F
def q(s):return F(str(s))
rho=q('.5');eta=q('.041');A=q('.066');L=q('.156')
# Upward rational bounds; these two are the only new square roots.
sr=q('.708');sz=q('.731')
assert sr*sr>rho and sz*sz>rho/q('.9375')
scale=q('.24219')**2/(4*L)
a=A-scale*q('.7902');b=scale*q('.1163')*sz
c=scale*(q('.7902')+q('.1163')*rho)
assert a<0
vertex=c-b*b/(4*a)
end0=q('.15625')**2/(4*A);end1=(L+eta*sr)/2
cost=vertex+max(end0,end1)
assert cost<q('.175')
assert q('.552269')**2>q('.305') and q('.441929')**2>q('.1953')
rhs=q('.552269')+q('.175')*q('.441929')
assert rhs<q('.63')
# For t>=.63, derivative of t-.175 sqrt(.31 t) exceeds 1-.175/2.
assert q('.31')<q('.63')
print('T269 replacement cost upper:',float(cost),'< .175')
print('At t=.63 upper RHS:',float(rhs),'; strict increasing gap thereafter')
print('Missing T269a dependency repaired: t<.63')
