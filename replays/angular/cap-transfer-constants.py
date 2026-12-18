"""Directed exact rational enclosures for all kernel prices used in R186-189.
Exponential enclosures use a Taylor polynomial plus an absolute remainder.
"""
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
import json
class I:
 def __init__(self,a,b=None):self.lo=F(str(a)) if not isinstance(a,F) else a;self.hi=self.lo if b is None else (F(str(b))if not isinstance(b,F)else b)
 def __add__(self,x):x=cv(x);return I(self.lo+x.lo,self.hi+x.hi)
 __radd__=__add__
 def __neg__(self):return I(-self.hi,-self.lo)
 def __sub__(self,x):return self+-cv(x)
 def __rsub__(self,x):return cv(x)+-self
 def __mul__(self,x):x=cv(x);q=[a*b for a in [self.lo,self.hi]for b in [x.lo,x.hi]];return I(min(q),max(q))
 __rmul__=__mul__
 def __truediv__(self,x):x=cv(x);assert x.lo>0;return self*I(1/x.hi,1/x.lo)
 def __rtruediv__(self,x):return cv(x)/self
 def __pow__(self,n):
  if n==0:return I(1)
  if n<0:return 1/(self**(-n))
  out=I(1)
  for _ in range(n):out=out*self
  return out
 def sqrt(self):
  assert self.lo>=0;d=10**35
  return I(F(isqrt(self.lo.numerator*d*d//self.lo.denominator),d),F(isqrt(self.hi.numerator*d*d//self.hi.denominator)+1,d))
 def exp(self):
  assert max(abs(self.lo),abs(self.hi))<=1
  def e(x):
   s=sum((x**k/factorial(k)for k in range(41)),F(0));r=3*abs(x)**41/factorial(41);return s-r,s+r
  return I(e(self.lo)[0],e(self.hi)[1])
 def rec(self):
  d=10**30;lo=F(self.lo.numerator*d//self.lo.denominator,d);hi=F(-((-self.hi.numerator*d)//self.hi.denominator),d)
  return {'lower':str(lo),'upper':str(hi),'lower_decimal':float(lo),'upper_decimal':float(hi)}
def cv(x):return x if isinstance(x,I)else I(x)
pi=I('3.14159265','3.14159266');sp=pi.sqrt();out={}
def fmin(P,A):
 P,A=cv(P),cv(A)
 return (-I('1.33')*P+I('3.323')*A/(3*(1+I('.75')*A*6/I('3.323')))).exp()/(6*(1+I('.75')*A*I('1.33'))**2)
def beta(P):
 P=cv(P);return sp/8*(-2*P/sp).exp()/(1+4*P/(3*sp))
def halfcurv(P,d):
 P,d=cv(P),cv(d)
 pos=15*sp/144*(-I('1.806')*P).exp()/(1+I('.75')*I('1.806')*P)**4
 neg=3*sp/(16*d*d*d.sqrt())
 return (pos-neg)/2
rows=[('186k16','.254','.155','.102','.139','.094'),('186k15','.262','.150','.101','.137','.095'),('188k16','.254','.159','.102','.139','.094'),('188k15','.262','.153','.101','.137','.095'),('188last','.281','.150','.098','.133','.096'),('189k16','.254','.162','.102',None,'.094'),('189k15','.262','.156','.101',None,'.095'),('189last','.283','.152','.098',None,'.097'),('S98zzs','.278','.150','.10003','.13389','.10420')]
for name,P,A,f,be,rho in rows:
 fl=fmin(P,A);bl=beta(P);cc=halfcurv(P,'1.14' if name=='S98zzs'else '1.175')
 assert fl.lo>F(f) and cc.lo>-F(rho)
 if be:assert bl.lo>F(be)
 out[name]={'f1':fl.rec(),'radial_beta':bl.rec(),'half_curvature':cc.rec()}
# Gamma upper moments controlling the global F tangent and slope.
def gamma(P,A,R):
 P,A,R=map(cv,[P,A,R]);return P*(3*sp/(4*(2*R).sqrt())+2*A/R)+A*(15*(2*pi).sqrt()/(8*R*R.sqrt())+6*A/(R*R))
for name,P,A,cap1,cap2 in [('186','.262','.155','.52','.5'),('187ext','.283','.164','.55','.37'),('S98zzs','.278','.150','.510','.330')]:
 vals=[gamma(P,A,k)for k in [2,3]];assert vals[0].hi<F(cap1)and vals[1].hi<F(cap2)
 out['gamma_'+name]=[x.rec()for x in vals]
# R187 retained quadratic and flat radial derivative.
m=8/(3*sp)
quad=3*sp/64*(-I('.283')*m+I('.164')*m**3/(3*(1+I('.75')*I('.164')*m))).exp()/(1+2*I('.164')*m/3)**2
assert quad.lo>F('.046');out['R187_quadratic']=quad.rec()
def moment(n):
 # integral t^n exp(-t²), using exact integer/half-integer gamma recurrence.
 if n%2:return I(F(factorial((n-1)//2),2))
 z=sp/2
 for j in range(n//2):z=z*I(F(2*j+1,2))
 return z
flat=sum(((-I('.22'))**j*moment(j+2)/I(2*factorial(j)) for j in range(7)),I(0))
assert flat.hi<F('.1738');out['flat_radial_upper']=flat.rec()
# R270 normalized slopes and M bounds.
for d,cap in [('1','1'),('1.113','.91')]:
 d=cv(d);alpha=(5/(2*d)+I(F(7,6))*8*I('.283')/(3*(pi*d).sqrt()))/3
 assert alpha.hi<F(cap);out['R270_alpha_'+str(d.lo)]=alpha.rec()
Mupper=3*sp/(32*I('1.113')**2*I('1.113').sqrt());assert Mupper.hi<F('.128');out['R270_M_upper']=Mupper.rec()
for c,goal in [('.1415','.094'),('.20942','.089')]:
 c=cv(c);val=3*sp/32*(-I('.283')*m+c*m**3/(3*(1+I('.75')*c*m))).exp()/(1+2*c*m/3)**2
 assert val.lo>F(goal);out['R270_M_'+str(c.lo)]=val.rec()
# Degree-nine global Taylor lower bounds for the flat radial values.
for b0,P,goal in [('.25083','.254','.16861'),('.25910','.262','.16725'),('.267','.283','.16363')]:
 base=sum(((-I(P))**j*moment(j+2)/I(2*factorial(j))for j in range(10)),I(0));val=base+I('.017')*I(b0)**2
 assert val.lo>F(goal);out['R270_beta_'+P]=val.rec()
# Gaussian transported tangent losses for k16/15 (all s, with a separate high tail).
for lam,cap0,cap1,tail in [('1.28','.132','.138','.069'),('1.35','.121','.127','.064')]:
 lam=cv(lam);R0=(1+lam).sqrt()
 def second(s):
  v=(lam+cv(s)**2).sqrt();return (v+2*R0)/(2*R0**3*(v+R0)**2)
 f0=(pi/2).sqrt()*I('1.5')/I('1.53').sqrt()*second(0) if lam.lo==F('1.28')else (pi/2).sqrt()*I('1.5')/I('1.60').sqrt()*second(0)
 f1=(pi/2).sqrt()*(1+1/lam).sqrt()*second('.5');ft=(pi/2).sqrt()*(1+1/lam).sqrt()*second(3)
 assert f0.hi<F(cap0)and f1.hi<F(cap1)and ft.hi<F(tail)
 Fcost=4/(3*(1+lam)**2)*(1+(1+lam).sqrt())/(2*lam)
 assert Fcost.hi<F('.252'if lam.lo==F('1.28')else'.227')
 out['tangent_'+str(lam.lo)]=[z.rec()for z in [f0,f1,ft,Fcost]]
# Moment apertures after the already independently verified inverse bootstraps.
for name,P,B,L,T,Y,mfloor,mucap in [
 ('186k15','.262','.039','.24','.187','.578','.940','.400'),
 ('188k15','.262','.040','.28','.214','.590','.950','.385'),
 ('188last','.281','.040','.30','.214','.557','.940','.410'),
 ('189k15','.262','.0405','.30','.228','.602','.949','.390'),
 ('189last','.283','.0405','.24','.173','.566','.952','.380')]:
 P,B,L,T,Y=map(cv,[P,B,L,T,Y]);Q=1-B-P*P*L
 vv=(L.sqrt()+(T/(1-B)).sqrt())**2/2
 mm=(Q-P*P*vv).sqrt();mu=(P*(T+Y)+I(F(4,27)))/Q
 assert mm.lo>F(mfloor) and mu.hi<F(mucap)
 out['moments_'+name]={'m':mm.rec(),'mu':mu.rec()}
for lam,cap in [('1.28','.183'),('1.35','.174')]:
 z=(pi/2).sqrt()/(2*(1+I(lam))*(1+I(lam)).sqrt());assert z.hi<F(cap)
assert F('.138')+F('.15')*F('.252')<F('.176')
assert F('.127')+F('.155')*F('.227')<F('.163')
assert F('.069')+F('.164')*F('.252')+F('.018')<F('.1325')
assert F('.812')/3+F('.164')*2/27<F('.288')
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
for k,v in out.items():
 print(k, {j:(q['lower_decimal'],q['upper_decimal'])for j,q in v.items()}if isinstance(v,dict)and 'lower'not in v else (v['lower_decimal'],v['upper_decimal'])if isinstance(v,dict)else [(q['lower_decimal'],q['upper_decimal'])for q in v])
print('ALL EXACT TRANSPORT CONSTANT CHECKS PASSED')
