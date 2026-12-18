"""Directed checks of S18/R264/R266 opposing faces, size outputs and S20 tangent."""
from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));rt=iv.sqrt
def hi(tag,v,cap):
 cap=q(cap);assert v.b<cap.a,(tag,v,cap)
 print(tag,'margin',float((cap-v).a))
def lo(tag,v,cap):hi(tag,-v,-q(cap))
E=lambda l:q('.04465')-q('.0348')*l+q('.00672')*rt(l)
hi('S18 lambda face',q('1.00405')/4+E(q('.29')),'.29')
lo('S18 gamma face',q('.575')-rt(q('.575')/2)-E(q('.2875'))-q('.035')**2*q('.604')*q('.55')/4,0)
hi('S18 t face',rt(q('.575')/2)*(1+q('.146')*rt(q('.6'))+q('.146')**2*q('.6')/8),'.6')
g=q('.495');e=q('.0324')*q('1.087')
floor=g-q('1.505')*e+q('.2')*(g-e)**2/(1-q('1.2')*g);lo('S18 first gamma floor',floor,'.546')
y=1-q('.575')*q('.546')*q('.20');floor=g-q('1.505')*e+q('.2')*(g-e)**2/(y-q('1.2')*g);lo('S18 second gamma floor',floor,'.56')
gam=q('.575');yy=1-q('.134')*gam;final=(gam-g+(2*yy-g)*e)*(yy-q('1.20')*g)-q('.20')*(g-yy*e)**2
hi('S18 D face',final,0)
# R264 one fixed reciprocal scale. Source E retains the actual gamma.
ga=q('.585');ell=q('.607');g=q('.494');e=q('.020')
Ec=lambda lam:q('.05678')-q('.134')*(q('.65')-ga)-q('.0315')*lam+q('.01242')*rt(lam/2)
lo('R264 gamma face',ga-rt(ga/2)-Ec(ga/2)-q('.0001'),0)
hi('R264 lambda face',q('.25125')+Ec(q('.30')),'.30')
r=ga-g+(2-g)*e;size=(1-g)*r/((g-e)**2+(g+ell*ga)*r)
hi('R264 size',size,'.188')
hi('R264 t',rt(ga/2)*(1+q('.16')*rt(q('.61'))+q('.16')**2*q('.61')/8),'.61')
# R266 narrow twin polar.
ga=q('.604');g=q('.492');e=q('.46')*q('.0484');ell=q('.579')
Ec=lambda lam:q('.06217')+(q('.01975')-q('.06788584'))*lam+q('.01634')*rt(lam/2)
lo('R266 gamma face',ga-rt(ga/2)-Ec(ga/2)-q('.00014'),0)
hi('R266 lambda face',(1+q('.0484')/8)/4+Ec(q('.306')),'.306')
r=ga-g+(2-g)*e;size=(1-g)*r/((g-e)**2+(g+ell*ga)*r)
hi('R266 size',size,'.216')
hi('R266 t',rt(ga/2)*(1+q('.16')*rt(q('.620'))+q('.16')**2*q('.620')/8),'.620')
print('Static pressure/angular/size tightenings passed directed intervals.')
# G307 normal contraction: value at .50 and slope throughout [.50,1.4].
import sympy as sy
k=sy.Symbol('k');R=sy.Rational
V=R('.20')+R('.126')*k
C=R('.25')-R('.35')*(R('.493')-R('.06028')*k)+R('.010')+R('.04')*k*(V*V+R('.004'))
W=R('.007')*(k+R('.65'))+R('.95')*R('.33')*V*V;J=R('.41')*R('.22')*V+R('.07')*R('.17')
Fp=sy.Poly(C+W*W/R('.370')+J*J/R('.396'),k)
f=lambda val:q(str(Fp.eval(R(val))))
# exact rationals are converted by numerator/denominator, not decimal parsing.
def rat(v):v=sy.Rational(v);return q(v.p)/q(v.q)
lo('G307 normal face',q('.969')*q('.5')-q('.085')*rt(q('.5'))+q('.112')-5*rat(Fp.eval(R('.5'))),0)
lo('G307 normal slope',q('.9')-5*rat(Fp.diff().eval(R('1.4'))),0)
assert all(c>=0 for c in Fp.all_coeffs())
# S25 unshifted normal contraction, convex polynomial on its entire physical interval.
V=R('.193')+R('.145')*k;W=R('.011')*(k+R('.675'))+R('.22')*R('1.39')*R('.35')/R('.40')*V*V;J=R('.42')*R('.211')*V+R('.05')*R('.177')
P=sy.Poly(R('.25')-R('.343')*(R('.492')-R('.073')*k)+R('.0484')*(R('.492')**2+k*V*V)+W*W/R('.368')+J*J/R('.48'),k)
assert all(c>=0 for c in P.all_coeffs())
for kk in ['.46','.80']:lo('S25 normal face '+kk,(q('.972')*q(kk)+q('.110'))/5-rat(P.eval(R(kk))),0)
# S24/S24a exact exterior damping predictor.
for B,w,D,gam,z0,target in [('.20','.435','.30','.65','.20','.607'),('.20','.435','.30','.49','.12','.607'),('.22','.435','.30','.65','.20','.578'),('.22','.435','.30','.49','.12','.578'),('.22','.452','.315','.675','.235','.579'),('.22','.452','.315','.553','.125','.579')]:
 B,w,D,gam,z0=map(q,[B,w,D,gam,z0]);g=q('.492');ss=q('1.10');e=q('.80')*B*B
 mm=g/gam*(1-e/(g*g*(1-D*e)));QB=((1+ss*B)**2/(1+q('.47')*ss*B)**2-1)/ss
 PP=1-(ss+B)/(1+ss*w)*(w+(g*B-w*mm)/(1+ss*g*B))-B*(1-z0)*QB
 lo('S24 exterior '+target,(PP+z0*B/q('.649'))/(1+B/q('.649')),target)
print('Normal contraction and damped exterior displacement comparisons passed.')
