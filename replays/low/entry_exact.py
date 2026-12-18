"""Additional exact rational interval checks for S12 and T257 entry.
Uses only the owned outward root arithmetic, no numerical oracle.
"""
import rational_interval as mp
Q=mp.mpf
def M(*args): return list(map(lambda v:Q(str(v)),args))
B=Q('.15')
rows=[M(2.5,1,1.61,.300,2.895,.976,3.310,1.63,1.019,1.47,.942,.474,1.65),
 M(1.65,.474,1.33,.502,2.498,.944,2.180,1.22,.808,.90,.958,.382,1.47),
 M(1.47,.382,1.29,.560,2.440,.938,2.066,1.18,.785,.823,.960,.371,1.443)]
for i,row in enumerate(rows):
 w,r,l,alpha,H,J0,J,tau,T,L,m,rout,wout=row
 assert l>1/((1-B**4)*(1-B*w))
 K=(1+Q('1.13')*w)/((1-B**4)*(1-B*w))
 assert alpha<2/K-B*B
 assert H>l+mp.sqrt(l/Q('.977'))
 assert J0>(Q(4)/3+B*H)/(2-Q('1.25')*B)
 assert J>(Q(4)/3+B*H)*(1/(1-Q('.625')*B)+r*r/((Q(4)/3)*Q('.977')))
 ta=Q('.62')/(1-B*mp.sqrt(J*l)-B*B*l)**2
 assert tau>ta and T>Q('.62')+B*B*(J+2)/alpha
 assert L>l*tau/(1+alpha*l*tau)
 mm=mp.sqrt(1-B*B*(1+2*L+T/Q('.977')))
 assert m<mm
 rr=(B*(1+T)+B*B*T*mp.sqrt(H*(Q('2.5')*J0+H)))/(m**3)
 assert rout>rr
 z=B*B*(1+L)
 assert wout>B+mp.sqrt(T*(2+z)/(1-z))
 print('S12 row',i+1,'PASS')
for D,T,L,mlow,rhigh in [M(1,.785,.823,.966,.348),M(.5,.590,1.29*.590,.969,.303)]:
 # Decimal product in the second row is reset to its intended exact value.
 if D<Q(1): L=Q('1.29')*Q('.590')
 HD=L+mp.sqrt(L*Q('.295')*D/Q('.977'))
 mm=mp.sqrt(1-B*B*(1+2*L+Q('.295')*D/Q('.977')))
 rr=(B*(1+T)+B*B*mp.sqrt(HD*(Q('2.5')*Q('.938')*T+HD)))/(mm**3)
 assert mm>mlow and rr<rhigh
 print('S12 refined m,r PASS:',float(mm),float(rr))
assert Q('.595')*(Q('.595')-B)**2>B*Q('.785')
assert Q('.595')**2/(1-B*Q('1.443'))<Q('.452')
assert (1-Q('.0411')*Q('.452'))/(2+Q('.0411'))>Q('.480')
assert 1/(1-Q('.452'))<Q('1.83')
print('S12 operator ceilings: PASS')

# T257 first-sign product, s>=2: v=s-3>=-1.
import sympy as sy
R=sy.Rational
v,b=sy.symbols('v b')
poly=R('.075')*v**4+R('.55755')*v**3+R('.883303275')*v**2-R('.33719995')*v+R('.281238675')
quadratic=R('.883303275')-R('.55755')
assert R('.33719995')**2-4*quadratic*R('.281238675')<0
for h2,h1,h0,d0,end0,end1 in [map(R,['.707','.318','.341','.293','.061','.047']),map(R,['.816','.210','.234','.184','.024','.019'])]:
 mu=1-R('1.8')*b
 cost=(mu*d0+b*h1/2)**2/(2*h2)+b*b*h0/2+b**3*mu
 assert cost.subs(b,0)<end0 and cost.subs(b,R('.15'))<end1
 # f'' is positive: its constant is positive and the remaining part
 # 6b-21.6b^2 is nonnegative on [0,.15].
 assert sy.diff(cost,b,2).subs(b,0)>0
 assert sy.expand(sy.diff(cost,b,2)-sy.diff(cost,b,2).subs(b,0))==6*b-R('21.6')*b*b
print('T257 large-s sign polynomial and convex cost endpoints: PASS')
