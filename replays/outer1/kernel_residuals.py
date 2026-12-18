"""Independent exact lower-kernel ODE residual checks for R55/R58/R60/R61/S56."""
from independent_radial import R,x,q,bern
from fractions import Fraction

def lowerR(p,mid,radius):
 z=p.compose(x,q(mid)+q(radius)*x);return z.get((0,),0)-sum(abs(v) for (j,),v in z.items() if j>0)
def check(tag,lo,hi,plus,minus=None,xmax='1.6'):
 lo,hi=map(q,(lo,hi));mid=(lo+hi)/2;rad=(hi-lo)/2;rr=x;scale=rr**3/8
 for sg,co in [(1,plus)]+([(-1,minus)] if minus else []):
  ss=[]
  for j,v in enumerate(co):
   if v=='q0':ss.append(rr**3/16+rr/8)
   elif v=='q1':ss.append(sg*(rr**4/48-q(Fraction(1,6))))
   else:ss.append(q(v)*scale)
  def c(i):return ss[i] if 0<=i<len(ss) else R.zero
  coeff=[]
  for i in range(2,len(co)+4):
   pol=(sg*scale if i==2 else R.zero)+sg*(rr*rr-i-2)*c(i-2)+2*rr*c(i-3)+sg*c(i-4)-(i+1)*rr*c(i-1)
   coeff.append(lowerR(pol,mid,rad))
  if co[1]=='q1':assert coeff[0]==0,(tag,sg,'doublezero',str(coeff[0]));coeff=coeff[1:]
  # Bounds need not all be positive; verify their resulting polynomial on whole x aperture.
  p=sum((z*x**j for j,z in enumerate(coeff)),R.zero);xm=q(xmax if sg==1 else {'R060':'.746','R061':'.743','S056':'.712'}[tag])
  mins=[]
  for j in range(16):
   l=xm*j/16;w=xm*(j+1)/16;m=min(bern(p.compose(x,l+(w-l)*x),p.degree()));assert m>0,(tag,sg,j,float(m));mins.append(float(m))
  print(tag,'side',sg,'residual/x power min',min(mins),'coefficient bounds',list(map(float,coeff)),flush=True)
# R55 x coefficient is R^2(4-R^2)/16 >= 0; remaining residual starts at x^2.
check('R055','1.966','2',['.75','.14','.28','.14'],xmax='1.14')
check('R058','1.955','1.967',['q0','.146','.35','.05','.10'],xmax='1.405')
check('R060','1.942','1.956',['q0','q1','.357','.052','.115'],['q0','q1','.357','-.059','.114'],xmax='1.508')
check('R061','1.931','1.943',['q0','q1','.358','.048','.112'],['q0','q1','.358','-.059','.112'],xmax='1.619')
check('S056','1.919','1.932',['q0','q1','.357','.044','.107'],['q0','q1','.357','-.059','.114'],xmax='1.531')
# The monotonicity coefficient of K0 in j below R is negative throughout all used apertures.
assert 2*q('1.2')*(2*q('1.2')-1)-(2-q('1.2')**2)*(2+q('1.2')-q('1.2')**2)>0
print('KERNEL RESIDUALS PASS',flush=True)
