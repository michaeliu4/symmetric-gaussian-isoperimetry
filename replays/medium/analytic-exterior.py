"""Independent directed Gaussian moment averages and exterior derivative prices."""
import sympy as s
from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));root=iv.sqrt
w=s.Symbol('w');R=s.Rational

def interval(x):
 x=s.Rational(x);return q(x.p)/q(x.q)
def check(name,val,upper):
 assert val.b<q(upper).a,(name,val,upper)
 print(name,'upper',float(val.b),'margin',float((q(upper)-val).a))
def lower(name,val,low):check(name,-val,-q(low))
def avg(poly,k,rho):
 ans=q(0)
 for (j,),c in s.Poly(s.expand(poly),w).terms():
  mom=(2/q(rho))**(q(j)/2)*iv.gamma(q(k+j+1)/2)/iv.gamma(q(k+1)/2)
  ans+=interval(c)*mom
 return ans
for tag,b,rho4,rho5,cap4,cap5,cap3,ys in [
 ('T263','.22','2.224','2.224','.722','.638','.698',['.5','.7']),
 ('T263a','.20','2.225','2.225','.741','.659','.718',['.5','1']),
 ('T263b','.22','2.222','2.222','.722','.638','.700',['.5','1'])]:
 for y in ['.5','1']:
  bb,yy=R(b),R(y);psi=bb*w*(1-2*yy/3)+bb**2*yy*w*w/3+bb*yy*w**3/3
  h=1-bb*w/4+bb**2*w*w/15;ex=1-psi+psi**2/2
  check(tag+' Fqq y='+y,avg(ex,4,rho4),cap4)
  check(tag+' Lprime y='+y,avg(ex*h,5,rho5),cap5)
 for y in ys:
  bb,yy=R(b),R(y);psi=bb*w*(1-2*yy/3)+bb**2*yy*w*w/3+bb*yy*w**3/3
  h=1-bb*w/4+bb**2*w*w/15
  check(tag+' L y='+y,avg((1-psi+psi**2/2)*h,3,'2'),cap3)
# The D_b' tangent in T260b, rederived by wedge-monomial integration.
b,v,z,r=s.symbols('b v z r');psi=-b*z-2*v*r+v*v*r*r-s.Rational(2,3)*v**3*r**3+v*z**3/3-v*v*z**4/4+b*v*(z*z/2-v*z**3/3)
poly=s.Poly(s.integrate(r*(r+b)*(R('1.38')+psi),(r,0,z)),z)
expr=0
for (j,),c in poly.terms():expr+=c*s.gamma(R(j+1)/2)/2
# Closed polynomial printed in T260b, before e^(-.38).
printed=R('.23')+R('.38')*s.sqrt(s.pi)*b/8-b*b/4+(-s.sqrt(s.pi)/12+3*s.sqrt(s.pi)*b*b/32)*v-(R(1)/20+49*s.sqrt(s.pi)*b/384+b*b/6)*v*v-(5*s.sqrt(s.pi)/48+2*b/15)*v**3
assert s.simplify(expr-printed)==0
for cap,dfloor,Nfloor,d2 in [('.18','.141','.175','.410'),('.20','.138','.169','.420'),('.22','.135','.164','.432')]:
 bb=q(cap);pi=iv.pi
 value=iv.exp(q('-.38'))*(q('.23')+q('.38')*root(pi)*bb/8-bb*bb/4+(-root(pi)/12+3*root(pi)*bb*bb/32)*bb-(q(1)/20+49*root(pi)*bb/384+bb*bb/6)*bb*bb-(5*root(pi)/48+2*bb/15)*bb**3)
 lower('Dprime b='+cap,value,dfloor)
 nv=iv.exp(q('-.20'))*(q('1.20')*root(pi)/8-bb/4-15*root(pi)*bb*bb/128)
 lower('N b='+cap,nv,Nfloor)
 dder=4*bb/(3*(2-bb*bb)**2)+3*root(pi/2)/(2*(2-bb*bb)**q('2.5'))
 check('minus Dsecond b='+cap,dder,d2)
print('All exterior Gaussian averages and derivative prices passed; exact wedge expansion matches T260b.')
# Radial and cross majorant pairs on the complete compact s intervals.
for tag,r0sq,rad,cross,end,rows in [
 ('T263','1.966','.722','.638','1.105',[['0','.8','.154','.129'],['.8','1','.133','.156'],['1','1.105','.124','.168']]),
 ('T263a','1.96','.741','.659','1.10',[['0','.8','.158','.133'],['.8','1','.136','.162'],['1','1.10','.128','.173']]),
 ('T263b','1.9516','.722','.638','1.105',[['0','.8','.155','.130'],['.8','1','.134','.158'],['1','1.105','.125','.170']])]:
 r0=root(q(r0sq))
 for a,b,aa,bb in rows:
  rr=root(1+q(a)**2);M=root(iv.pi)*(rr+2*r0)/(2*r0**3*(rr+r0)**2)
  ss=q(b);qq=ss*ss;C=2*root(ss+1)*qq*(qq+3)/(3*q(r0sq)**2*(1+qq)**2)
  check(tag+' M at '+a,q(rad)*M,aa);check(tag+' C at '+b,q(cross)*C,bb)
# Full tail follows from monotonicity; check the derivative at its minimum s=sqrt3,t=1.
for rb,N in [('.215','.228'),('.228','.229'),('.216','.230')]:
 ss=root(q(3));lower('tail derivative '+rb,q(rb)*(ss-1)*(3*ss+1)-2*q(N)*ss,0)
# Mean slopes and joins, using exactly the rounded valid preceding caps.
for label,U,lam,D,H,j,target in [('T263-row1','.777','.550','.208','.952','1.161','1.299'),('T263-row2','.705','.500','.215','.894','1.041','1.184')]:
 U,lam,D,H,j=map(q,[U,lam,D,H,j]);d=(U+q('.22')/q('.135')*(q('.215')*H+q('.080')*j-q('.164')*(U-lam)+q('.70')*q('.121')*q('.22')*U))/(1-q('.22')/q('.135')*q('.216')*D*U)
 check(label,d,target)
d=(q('.655')+q('.20')/q('.138')*(q('.228')*q('.612')+q('.085')*q('.890')-q('.90')*q('.169')*q('.325')+q('.20')*q('.125')*q('.655')))/(1-q('.20')/q('.138')*q('.210')*q('.195')*q('.655'))
check('T263a slope',d,'.960')
for U,ll,H,j,tar in [('.660','.35','.666','.98','1.022'),('.650','.33','.635','.95','.992')]:
 U,ll,H,j=map(q,[U,ll,H,j]);d=(U+q('.22')/q('.135')*(q('.216')*H+q('.080')*j-q('.164')*q('.20')/q('.22')*(U-ll)+q('.22')*q('.123')*U))/(1-q('.22')/q('.135')*q('.216')*q('.19')*U)
 check('T263b slope '+tar,d,tar)
seam=q('.171')*(q('.173')*q('.60')+q('.18')*(q('.228')*q('.29')+q('.330')*(q('.756')+q('.31')*q('.020'))+q('.120')*q('.725')))/q('.141')
check('S21 seam preliminary',seam,'.21422')
seam2=q('.60')+q('.18')*(q('.228')*q('.29')+q('.330')*q('.575')+q('.120')*q('.725')-q('.097')*q('.60'))/q('.141')
check('S21 seam final',seam2,'.967')
print('All compact radial/cross pairs, unbounded-tail derivatives, and active exterior mean joins passed.')
