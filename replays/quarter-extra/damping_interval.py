"""T270 Gaussian damping and slope constants, exact rational interval arithmetic."""
from interval_core import *
import sympy as S
w=S.symbols('w');R=S.Rational
for k,rho,cap,h in [(4,'2','.706',False),(4,'2.23','.723',False),(4,'4','.820',False),(5,'2.23','.638',True),(3,'2','.700',True)]:
 vals=[]
 for y in [R(1,2),R(1)]:
  b=R(22,100);psi=b*w*(1-2*y/3)+b*b*y*w*w/3+b*y*w**3/3
  p=1-psi+psi*psi/2
  if h:p*=1-b*w/4+(b*w)**2/15
  poly=S.Poly(S.expand(p),w);ans=I(0)
  for (j,),c in poly.terms():ans+=I(F(int(c.p),int(c.q)))*moment(k,j,I(rho))
  assert ans<I(cap);vals.append(ans)
 print('upper',k,rho,vals,'<',cap)
for k,i,q,cap in [(5,1,'.49','.32596'),(5,1,'.9375','.41563'),(3,0,'.9375','.55627')]:
 q=I(q);a=I('.25');rho=1+q;z1=moment(k,1,rho);z3=moment(k,3,rho);z4=moment(k,4,rho)
 ex=-I('.25')*z1+q*a*z3/(3+I('2.25')*a*z4/z3)
 val=ex.exp()/((1+2*a*z1/3)**i*(1+3*a*z1/4)**2)
 # derivative upper: positive term q*z3/3; negative denominators maximized at a=.25
 der=q*z3/3-i*(2*z1/3)/(1+2*a*z1/3)-2*(3*z1/4)/(1+3*a*z1/4)
 assert der<0 and val>I(cap)
 print('lower',k,i,q,val,'>',cap,'a derivative',der)
# Uniform D prime bound from a direct exponential tangent, c=1/2.
b=I('.25')
f=I(1)/4-SQRTPI*b/48-I('.3')*b*b-I(53)*SQRTPI*b**3/384-I('.3')*b**4
bound=I('-.5').exp()*f;assert bound>I('.1316');print('uniform D prime',bound)
# N: a-polynomial is concave after b=.25; evaluate a=0 and a=.25.
for a in [I(0),I('.25')]:
 f=15*SQRTPI*a**3*b/128-a**3/15-a*a*b/6-9*SQRTPI*a*a/128+3*SQRTPI*a*b/32-b/4+SQRTPI*I('1.3')/8
 val=I('-.3').exp()*f;assert val>I('.1668');print('N endpoint lower',a,val)
# Uniform negative second derivative; no sign cancellation discarded unsafely.
r=I('1.9375');val=4*b/(3*r*r)+3*(PI/2).sqrt()/(2*r**F(5,2));assert val<I('.45');print('negative D second magnitude',val)
val=(PI/2).sqrt()/(2*r**F(3,2));assert val<I('.234');print('N upper',val)
# Row angular substitutions, using the same ceiling of the mean angle as in T270.
for Y,D,U,l,mcap,rcap,Jcap,jcap,dcap in [('.67','.21','.82','.58','.965','.245','1.72','1.40','1.125'),('.76','.207','.69','.37','.966','.254','1.40','1.08','.891'),('1','.215','.63','.31','.959','.316','1.36','1.06','.827'),('.67','.215','.85','.60','.964','.246','1.82','1.52','1.164'),('.82','.11','.69','.37','.968','.240','1.40','1.08','.866')]:
 Y,D,U,l=map(I,[Y,D,U,l]);h=1-Y/16
 mm=(h-D*(2*l+U/h)/16).sqrt();rr=(Y+D*(U+I('.25')*(I('4.2')*l*U).sqrt())/h)/(4*mm)
 assert mm>I(mcap) and rr<I(rcap)
 A=I(108)/I('9.7')**2+7*I(rcap)**2/3
 JJ=(A*U+I('.25')*(l+(l*U/h).sqrt()))*(1/I('.84375')+I(rcap)**2/(A*h))
 jj=((I(Jcap)/2).sqrt()+I(rcap)*(l/2).sqrt())**2+D*((U+I('.25')*(l*I(Jcap)).sqrt())/h)**2
 assert JJ<I(Jcap) and jj<I(jcap)
 chi=I(4)*I('.08')/3
 root=(U*(I('.62')*chi**2+(l/16)*(I('.170')**2/I('.9375')-I('.62')*chi**2))).sqrt()
 brace=root-chi*U-I('.22')*I('.155')*(U-l)+I('.25')*((chi-I('.08'))*((l*I(Jcap)).sqrt()+I('.25')*Y*l)+I('.170')*l+I('.030')*I(jcap)+I('.25')*Y*I('.125')*(U-l))
 dd=(U+brace/I('.130'))/(1-I('.25')*I('.225')*D*U/I('.130'))
 assert brace>0 and dd<I(dcap)
 print('T270 row',Y,D,U,'m r J j',mm,rr,JJ,jj,'displacement',dd,'<',dcap)
print('ALL DAMPING AND T270 ROW CHECKS PASSED')
# Repair the low-s mixed-sign argument without the unnecessary K_s<.08 assertion.
qq=I('.49');Ku=I('.638')*2*qq*(qq+3)/(3*I('1.9375')**2*(1+qq)**2)
assert Ku<I('.0873') and Ku-I('.08')<I('.0074')
assert I('.706')*I('.20')+I('.0274')<I('.170')
assert I('.706')*I('.20')+I('1.7')*I('.0074')**2/I('.120')<I('.170')
print('low-s two-sign repair ceiling',Ku,'PASSED')
