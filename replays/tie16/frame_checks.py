"""Independent directed-rational checks of V190--208 thresholds and centering.
All arithmetic is Fraction interval arithmetic. Roots are enclosed by integer
bisection on a 10^-24 grid; no floating operation decides a sign.
"""
from fractions import Fraction as F
from math import isqrt,comb
import json
S=10**24
class I:
 def __init__(self,x=0,h=None):
  if isinstance(x,I):self.l,self.h=x.l,x.h;return
  self.l=F(str(x)) if not isinstance(x,F) else x
  self.h=self.l if h is None else h
 def __add__(self,b):
  b=I(b);return I(self.l+b.l,self.h+b.h)
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,b):return self+-I(b)
 def __rsub__(self,b):return I(b)+-self
 def __mul__(self,b):
  b=I(b);v=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=I(b);assert b.l>0 or b.h<0;return self*I(1/b.h,1/b.l)
 def __rtruediv__(self,b):return I(b)/self
 def __pow__(self,n):
  assert isinstance(n,int)
  if n<0:return I(1)/(self**(-n))
  if n==0:return I(1)
  if n%2==0:
   return I(0 if self.l<=0<=self.h else min(self.l**n,self.h**n),max(self.l**n,self.h**n))
  return I(self.l**n,self.h**n)
 def root(self,n=2):
  assert self.l>=0
  def lower(x):
   v=x.numerator*S**n//x.denominator
   if n==2:return isqrt(v)
   lo=0;hi=1<<((v.bit_length()+n-1)//n)
   while hi-lo>1:
    mid=(lo+hi)//2
    if mid**n<=v:lo=mid
    else:hi=mid
   return lo
  return I(F(lower(self.l),S),F(lower(self.h)+1,S))
q=I
checks=[]
def lt(name,a,b):
 a,b=q(a),q(b);assert a.h<b.l,(name,a,b,float(a.h),float(b.l));checks.append((name,str(b.l-a.h)))
def gt(name,a,b):lt(name,b,a)
def mx(*vs):
 vs=list(map(q,vs));return I(max(x.l for x in vs),max(x.h for x in vs))
def quad_min(a,b,c):return c-b*b/(4*a)
def moment(w,p,cap=None):
 w,p=q(w),q(p);z=q('.254')**2/4
 C=w*((1+(2-z).root())/(1-z))**2
 lt('C < 6w',C,6*w)
 Cuse=6*w if cap is None else q(cap)
 if cap is not None:lt('C stated cap',C,Cuse)
 fourth=q('3.08')+2*(112*w).root()+((Cuse)**6*(q(2094546)*(1/p-1)**2)).root(7)
 return C,fourth
# First two frame packages: directional perturbation and inverse quadratic.
for tag,e,v,p,w,c in [('V190','.0602','.54','.26','.0069','.096'),('V192','.0592','.86','.28','.0105','.1217')]:
 raw=q(e)*q(v).root()*(3*(q('3.08')+(1+1/q(p))*(112*q(w)).root())).root(4)
 lt(tag+' directional Delta',raw,c)
lt('V190 K',(q('1.911')+q('.096')*q('4.367').root())/q('.852'),'2.49')
lt('V190 centered K',(q('.826')+q('.096')*q('4.367').root())/q('.852'),'1.21')
gt('V190 inverse coercivity',q('.493')-q('.096')**2/(4*q('.986')*q('.055')),'.4505')
lt('V190 inverse norm',q('1.017')/q('.4505'),'2.26')
gt('V190 accretivity',q('.983')*q('.493')-(q('.096')*q('.983'))**2/(4*q('.734')*q('.986')*q('.055')),1/q('2.34'))
lt('V192 K',(q('.225')/(q('.052')*q('.852'))).root()+q('.1217')*q('2.081')/q('.852'),'2.56')
lt('V192 centered',(q('.8319')+q('.1217')*q('2.081'))/q('.852'),'1.274')
# Chord inverse norm inequalities after substituting the lower m=m0+v0*x^2.
for tag,m,v,c,ss,ee,t,inv in [('V192','.495','.05148','.1217','.852','.052','.06584','2.33'),('V194','.503','.0499479','.128','.841','.04965','.066','2.33'),('V196','.511','.0482','.1244','.847','.0472','.0602','2.28'),('V198','.517','.04658','.1368','.837','.04505','.0595','2.33')]:
 m,v,c,ss,ee,t,inv=map(q,(m,v,c,ss,ee,t,inv));ch=ss+q('1.017')
 A=inv*v-(ch*(-ee+t*v))/2;B=-inv*c;C=inv*m-(1+ch*(1+t*m)-ss*q('1.017'))/2
 gt(tag+' inverse chord minimum',quad_min(A,B,C),0)
# Exact cubic Bernstein test for centered inverse in V192 / V194.
import sympy as sy
x=sy.symbols('x');R=lambda a:sy.Rational(str(a))
def bern_poly(poly,lo,hi):
 poly=sy.Poly(sy.expand(poly.subs(x,R(lo)+(R(hi)-R(lo))*x)),x);n=poly.degree()
 return [sum(poly.nth(k)*sy.Rational(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
for tag,poly,lo,hi in [
 ('V192 inverse', (R('.495')-R('.13387')*x)*(R('.983')*(R('.495')+R('.05148')*x*x-R('.1217')*x)-1/R('2.602'))-R('.191')*R('1.466')*R('.05148')*x*x/4,'0','2.081'),
 ('V194 inverse low',(R('.503')-R('.14208')*x)*(R('.983')*(R('.503')+R('.04994')*x*x-R('.128')*x)-1/R('2.58'))-R('.207')*R('1.564')*R('.04994')*x*x/4,'0','1.41'),
 ('V194 inverse high',(R('.503')-R('.14208')*x)*(R('.983')*(R('.305')*x*x-R('.128')*x)-1/R('2.58'))-R('.207')*R('1.564')*(R('.305')*x*x-R('.503'))/4,'1.41','2.204')]:
 bs=bern_poly(poly,lo,hi);assert min(bs)>0;checks.append((tag+' cubic Bernstein',str(min(bs))))
# V194/196/198 moment and centered-column gates.
for tag,w,p,Fmax,c,q0 in [('V194','.0128','.28','6.635','.128',q('1.10')*q('.0577')**2),('V196','.01075','.304','6.242','.1244',q('1.125')*q('.05636')**2),('V198','.0124','.291','6.55','.1368',q('1.39')*q('.05509')**2),('V200','.014','.288','6.825','.14','.00425')]:
 C,fourth=moment(w,p,{'V194':'.07671','V196':'.0645','V198':'.0744','V200':'.084'}[tag]);lt(tag+' position fourth',fourth,Fmax);lt(tag+' Delta coefficient',(3*q(Fmax)).root(4)*q(q0).root(),c)
for tag,m,v,c,ct,den,target in [('V196','.511','.0482','.1244','.198','1.575','2.48'),('V198','.517','.04658','.1368','.212','1.537','2.62')]:
 m,v,c,ct,den=map(q,(m,v,c,ct,den));a=quad_min(v,-q('1.11')*c,m);coef=q('.983')-ct*den/(4*a)
 gt(tag+' centered inverse',q('.983')*m-(q('.983')*c)**2/(4*coef*v),1/q(target))
# General pencil/resolvent packages. V200 uses its separate earlier norm proof.
rows=[
 ('V200','.21367','.260','.520','.829','.00425','.014','.288','.0535','.0589','2.225','2.10','.14','.0012','2.344','.73'),
 ('V202n24','.20984','.271','.535','.822','.004745','.01504','.279','.0526','.0574','2.300','2.161','.148','.0012','2.33','.73'),
 ('V202n25','.20620','.281','.542','.815','.005215','.01656','.270','.05172','.05670','2.368','2.220','.157','.0017','2.40','.73'),
 ('V206n26','.20276','.264','.550','.826','.00515','.0163','.271','.05085','.05581','2.375','2.234','.155','.0014','2.33','.73'),
 ('V206n27','.19948','.273','.556','.820','.00555','.0175','.264','.05003','.05530','2.440','2.289','.162','.0019','2.38','.73'),
 ('V208n27','.19948','.273','.557','.836','.00536','.01550','.264','.05003','.05510','2.440','2.289','.158','.0019','2.33','.626')]
quartics={
 'V200':['.5033','-.13622','.06704','-.008692','.002782'],
 'V202n24':['.51786','-.14395','.06652','-.00903','.00266'],
 'V202n25':['.52414','-.15272','.06507','-.00944','.00251'],
 'V206n26':['.53222','-.15079','.06385','-.00872','.00239'],
 'V206n27':['.53751','-.15762','.06247','-.00898','.00226'],
 'V208n27':['.53851','-.15372','.06259','-.00876','.00226']}
for row in rows:
 tag=row[0];a,n,m,ss,q0,w,p,tm,tp,X,M,c,loss,inv,cN0=map(q,row[1:])
 C,fourth=moment(w,p);lt(tag+' fourth and Delta',fourth, (c**4/(3*q0*q0)))
 D0=1+tm*m;Dm=D0-(1-2*tm*m)*n
 k=(M-m)/(4*(1-n)*Dm**2);hm=m/(1+tp*m);g1=3*m/(1+tp*m)**2;g2=3*m*(1-2*tp*m)/(1+tp*m)**3
 lt(tag+' variance debit',g2*k*(tp*c*X)**2/(g2-k),loss)
 cn=D0/(2*n)*(1/Dm**2-1/D0**2)
 gt(tag+' positive z coefficient',g1-c*X*cn,0)
 coeff=[hm-loss,-c/D0,g1*a*a,-c*cn*a*a,g2*a**4]
 # Every published quartic is a downward coefficient rounding on x>=0.
 for j,(actual,claimed) in enumerate(zip(coeff,quartics[tag])):gt(tag+' quartic coefficient '+str(j),actual,claimed)
 vv=list(map(R,quartics[tag]));poly=sum(v*x**j for j,v in enumerate(vv));sec=2*vv[2]-(6*vv[3])**2/(48*vv[4]);assert sec>0
 x0=R({'V200':'1.15','V202n24':'1.24','V202n25':'1.39','V206n26':'1.38','V206n27':'1.51','V208n27':'1.45'}[tag])
 lower=poly.subs(x,x0)-sy.diff(poly,x).subs(x,x0)**2/(2*sec)
 assert lower>R(row[-2])**-1,(tag,'inverse lower');checks.append((tag+' global quartic minimum margin',str(lower-1/R(row[-2]))))
 if tag!='V200':
  dh=(1/ss-q('.983'))/(2*(q('.983')/ss).root());cross=(m/(a/cN0-2*m*a*a)).root()
  secdelta=(M-m)/(2*(m*M).root())*dh+c*cN0/(a*cross)*(1+dh*dh).root()
  cap={'V202n24':'.38','V202n25':'.43','V206n26':'.40','V206n27':'.44','V208n27':'.363'}[tag]
  lt(tag+' twice projected pairing',2*secdelta**2,cap)
# Centering for all effective dimensions.
lt('n17 EZ2 upper',(q('.5')-1/(2*q('1.36')))*q('.875')+q('.0625')**2*(q('4.82')+q('8.09')*q('.875'))/2+q('1.05')**2*q('2.02')/16,'.28')
lt('n17 phi mean',q('.2625')*(q('.28')*q('2.02')).root()/q('.75')+q('.28')/(2*q('.75')**2),'.525')
lt('n17 centering',2*q('.041')/q('1.945')*(q('.85')*q('.525')**2+q('.17')*q('1.115')**2),'.019')
lt('n18 centering',2*q('.082')/q('1.94')*(q('.85')*q('.31')**2/q('.75')+q('.17')*q('.33')),'.014')
for n,C,c,A,D,u,budget in [(19,'.331','.078','1.175','.12','1.94','.017'),(20,'.352','.082','1.205','.156','1.94','.024'),(21,'.373','.086','1.233','.188','1.93','.033'),(22,'.387','.090','1.261','.217','1.93','.039'),(23,'.371','.089','1.252','.248','1.93','.042'),(24,'.379','.093','1.271','.237','1.93','.041')]:
 C,c,A,D,u=map(q,(C,c,A,D,u));lt(str(n)+' opposing linear coefficient',q('.17')*A-q('.85')*C,0)
 maximum=mx(q('.85')*C*C/q('.75'),q('.85')*c*c+q('.17')*A*A/4)
 lt(str(n)+' centering',2*D*maximum/u,budget)
for n,D,B,budget in [(25,'.249','1.14','.034'),(26,'.267','1.152','.038')]:lt(str(n)+' coupled centering',8*q('.85')*q('.26')**2/(3*q('1.93'))*q(D)*q(B)**4,budget)
u=q('2.017');J=q('.051')*(q('.36')+u/16)+(q('1.5')+q('.347'))*u/16
lt('n27 coupled second-moment centering',8*q('.85')/3*J*J/u*q('.284')*q('1.166')**4,'.040')
# Remaining normal aperture contradiction and direct/centered frame thresholds.
lt('V190 raw centered numerator',mx(q('1.911')-q('1.277')*q('.852'),q('1.277')-(1-q('1.277')*q('.0602')*q('1.081'))*q('.493')),'.826')
gt('V192 M upper root',q('1.961')**2-q('1.112')*q('.225')*q('1.961')-q('.225')*q('.775')/q('.052'),0)
lt('V192 centered numerator',mx(q('1.961')-q('1.285')*(q('.775')+q('.052')*q('1.02')*q('1.961')),q('1.285')-(1-q('.06584')*q('1.285'))*q('.495')),'.8319')
lt('V194 direct norm',(q('.241')/(q('.04965')*q('.841'))).root()+q('.128')*q('2.204')/q('.841'),'2.74')
lt('V194 centered norm',(mx(q('2.067')-q('1.353')*(q('.759')+q('.04965')*q('1.043')*q('2.067')),q('1.353')-(1-q('.066')*q('1.353'))*q('.503'))+q('.128')*q('2.204'))/q('.841'),'1.401')
for tag,X,s,c,qzero,k in [('V196','2.222','.847','.1244',q('1.125')*q('.05636')**2,'2.70'),('V198','2.165','.837','.1368',q('1.39')*q('.05509')**2,'2.68'),('V200','2.225','.829','.14',q('.00425'),'2.78')]:
 X,s,c,k=map(q,(X,s,c,k))
 first=(q('.233')/(q('.0472')*s)).root() if tag=='V196' else X/s.root()
 lt(tag+' correlated norm',first+((c*X)**2-qzero*(k*s)**2).root()/s,k)
lt('V196 centered norm',(mx(q('2.086')-q('1.365')*(q('.767')+q('.0472')*q('1.056')*q('2.086')),q('1.365')-(1-q('.0602')*q('1.365'))*q('.511'))+q('.1244')*q('2.222'))/q('.847'),'1.39')
lt('V198 centered norm',(mx(q('2.054')-q('1.38')*(q('.753')+q('.04505')*q('1.068')*q('2.054')),q('1.38')*q('.98816')-(1-q('.0595')*q('1.38'))*q('.5292'))+q('.1368')*q('2.165'))/q('.837'),'1.41')
def mu(a,X):return X*((1-(1-q('.254')**2/4)*X*X*a*a).root()-q('.127')*X*a)
# n22's earlier one-pass normal contradiction.
X=q('2.165');aa=q('.21226');AA=q('.22956')
gt('V198 mu lower',mu(AA,X),'1.7469');gt('V198 c/a lower',mu(aa,X)/(1-X*X*aa*aa),'2.2827')
gt('V198 heavy-normal lower',q('1.7469')*q('1.2827')**2/(q('.254')*(1-aa*aa*q('1.7469'))),'12.28')
lt('V198 curvature upper',q('.88')*(21*AA*AA+q('.254')*AA-1)/AA**3,'12')
lt('V198 M cap',mu(aa,X)+q('.254')*X*X*aa,'2.054')
for row in rows:
 tag=row[0];a,n,m,ss,q0,w,p,tm,tp,X,M,c,loss,inv,cN0=map(q,row[1:])
 if tag=='V208n27':continue # inherits the n27 X and M caps; stronger inputs only.
 cuts={'V200':['.21367','.224','.22917'],'V202n24':['.20984','.2181','.22635'],'V202n25':['.20620','.215','.2237'],'V206n26':['.20276','.210','.21635'],'V206n27':['.19948','.207','.21415']}[tag]
 dimension={'V200':22,'V202n24':23,'V202n25':24,'V206n26':25,'V206n27':26}[tag]
 for l,u in zip(map(q,cuts),map(q,cuts[1:])):
  low=mu(u,X)/(q('.254')*(1-l*l*mu(u,X)))*(mu(l,X)/(1-X*X*l*l)-1)**2
  up=(q('.612')*(dimension*u*u+q('.25342')*u-1)+q('.332')*2*q0/q('.25083')**2)/u**3
  gt(tag+' heavy-normal contradiction',low,up)
  gt(tag+' curvature-ratio monotonicity',-q('.612')*dimension*u*u-2*q('.612')*q('.25342')*u-3*(-q('.612')+q('.332')*2*q0/q('.25083')**2),0)
 lt(tag+' M cap',mu(a,X)+q('.254')*X*X*a,M)
for row in rows:
 tag=row[0];a,n,m,ss,q0,w,p,tm,tp,X,M,c,loss,inv,cN0=map(q,row[1:])
 hm=m/(1+tp*m);hp=X/((1-n+q('.25083')**2*n/4).root()+q('.25083')*n.root()/2)
 if tag in ['V200','V202n24','V202n25']:
  center,hh,cap={'V200':('1.454','.950','1.37'),'V202n24':('1.5075','.9885','1.45'),'V202n25':('1.554','1.030','1.54')}[tag]
  center,hh,cap=map(q,(center,hh,cap));lt(tag+' pencil lower',center-hh,hm);lt(tag+' pencil upper',hp,center+hh)
  value=hh*((1+tp*M-a*a*X*X)/ss).root()+c*X/ss
  gt(tag+' center bound monotone',c/ss-hh*a*a*X/(ss.root()*(1+tp*M-a*a*X*X).root()),0)
  lt(tag+' centered pencil norm',value,cap)
  if tag!='V200':
   k=q('2.91') if tag=='V202n24' else q('3.04')
   lt(tag+' norm via correlation',X/ss.root()+((c*X)**2-q0*(k*ss)**2).root()/ss,k)
 else:
  center,hh=('1.552','1.020') if tag=='V206n26' else ('1.595','1.060');center,hh=map(q,(center,hh))
  lt(tag+' pencil lower',center-hh,hm);lt(tag+' pencil upper',hp,center+hh)
  zeta,normcap={'V206n26':('.0963','2.94'),'V206n27':('.0997','3.05'),'V208n27':('.0982','3')}[tag];zeta=q(zeta)
  gt(tag+' reciprocal-normal root',zeta*zeta-q0*(3-(1+zeta)**2),0)
  lt(tag+' reciprocal normal norm',(((1+2*zeta)*X*X+w/(a*a))/ss).root(),normcap)
  shifts={'V206n26':[('.071','1.468',False),('.074','1.455',True)],'V206n27':[('.078','1.544',False),('.081','1.530',True)],'V208n27':[('.078','1.505',False),('.081','1.490',True)]}[tag]
  for ds,cap,projected in shifts:
   ds=q(ds);A=hh*hh+2*center*ds+ds*ds;D=A*a*a+(2*ds-A*tp)*a/cN0
   gt(tag+' shift positivity',2*ds-A*tp,0)
   V=A/ss*(1+c*c/(ss*D))
   if projected:V=V/(1+q0*(1+ss*D/(c*c)))
   lt(tag+(' projected' if projected else ' full')+' shifted norm',V.root(),cap)


# n17 predecessor frame used by B183, including the inverse-column radius.
px=(q('3.08').root()+(112*(1/q('.32')-1)**2*q('.0114')/(4*q('.999'))).root(4))**2
lt('n17 Delta coefficient',q('.0625')*q('.247').root()*(3*px).root(4),'.07')
lt('n17 centered numerator',mx(q('1.82')-q('1.15')*q('.898'),q('1.15')-(1-q('1.15')*q('.0635'))*q('.497')),'.791')
lt('n17 centered K',(q('.791')+q('.07')*(q('.208')/q('.0585')).root())/q('.898'),'1.03')
lt('n17 inverse norm',q('1.017')/(q('.484')-q('.07')**2/(4*q('.968')*q('.0585'))),'2.20')
lt('n17 relative Delta',q('.07')*(q('1.94')/(q('.93125')*q('.497'))).root(),'.144')
lt('n17 covariance inverse change',q('1.10')/16*(q('1.82')/q('.497')).root(),'.132')
lt('n17 inverse perturbation',q('.132')+q('1.017')*(q('.144')/q('.856'))/q('.497'),'.477')
lt('n17 inverse center',mx(1/q('.497')-q('1.28'),q('1.28')-1/q('1.82')),'.734')
lt('n17 inverse projected radius',q('.477')+q('.734'),'1.225')
lt('n17 radial mean',q('1.05')*(1+q('.0625')*(q('.4375')*q('2.02')).root()),'1.115')
gt('V198 normal lower',q('.04505')*q('.517')**2/q('1.017'),'.01184')
gt('V198 M lower',q('.517')*(1+2*q('.01184')),'.5292')

# Independently bound the signed-mean coefficients on the entire physical (L,p) domain.
centering_rows=[
 (18,'1','1.081','1.082','.26','.102','.38','.463','.074','.31'),
 (19,'1.033','1.108','1.12','.30','.104','.4','.487','.078','.331'),
 (20,'1.043','1.138','1.156','.28','.105','.43','.513','.082','.352'),
 (21,'1.056','1.166','1.188','.304','.106','.45','.539','.086','.373'),
 (22,'1.068','1.194','1.217','.291','.107','.424','.565','.090','.387'),
 (23,'1.079','1.187','1.248','.288','.104','.366','.559','.089','.371'),
 (24,'1.107','1.208','1.237','.279','.102','.345','.578','.093','.379')]
for row in centering_rows:
 n=row[0];B0,B1,t,p0,c,d,v,cneg,C=map(q,row[1:]);rmin=1+B1*(p0*p0-t)/4
 gt(str(n)+' negative-L ratio monotonicity',2-B1*t,0)
 Rp=1/(B0*(1-B0*t/4));ratio=mx(t,Rp)
 lt(str(n)+' Z2 mean coefficient',2*ratio/27,c)
 lt(str(n)+' ellZ coefficient',mx(2*(Rp.root()-1),(t.root()-1)*(q('1.5')+q('.5')/rmin)),d)
 lt(str(n)+' negative c2',B1*B1*q('2.02')/32,cneg)
 lt(str(n)+' signed-average intercept',c/2*(v+B1*B1*q('2.02')/16)+B1*B1*q('2.02')/16*(q('1.5')+d),C)
for n,B0,B1,t,p0,d,cneg,A in [(25,'1.125','1.230','1.249','.270','.345','.096','1.292'),(26,'1.1396','1.250','1.267','.271','.346','.099','1.312'),(27,'1.1537','1.271','1.284','.264','.347','.102','1.332')]:
 B0,B1,t,p0,d,cneg,A=map(q,(B0,B1,t,p0,d,cneg,A));rmin=1+B1*(p0*p0-t)/4;Rp=1/(B0*(1-B0*t/4))
 gt(str(n)+' negative-L ratio monotonicity',2-B1*t,0)
 lt(str(n)+' Z2 mean coefficient',2*mx(t,Rp)/27,'.102')
 lt(str(n)+' ellZ coefficient',mx(2*(Rp.root()-1),(t.root()-1)*(q('1.5')+q('.5')/rmin)),d)
 lt(str(n)+' negative c2',B1*B1*q('2.017' if n==27 else '2.02')/32,cneg)
 if n<27:
  J=q('.102')/2*(q('.396')+q('2.02')/16)+(q('1.5')+d)*q('2.02')/16
  lt(str(n)+' signed-average B2 coefficient',J,'.260')
  Cmin=q('.26')*B0*B0
 else:
  u=q('1.93');J=q('.051')*(q('.36')+u/16)+(q('1.5')+d)*u/16;Cmin=B0*B0*J
  lt('27 v/B2 input',q('.04514')/(2*q('.25083')**2),'.36')
  lt('27 u2 upper',2/(1-q('.25342')**2/8),'2.017')
  gt('27 J(u)^2/u increasing',((q('.051')+q('1.847'))/16)**2-(q('.051')*q('.36'))**2/q('1.93')**2,0)
 lt(str(n)+' opposing linear coefficient',q('.17')*A-q('.85')*Cmin,0)
 lt(str(n)+' constant-branch domination',q('.85')*cneg*cneg+q('.17')*A*A/4,q('.85')*Cmin*Cmin/q('.75'))
for d,cut,D in [(24,'1.14','.249'),(25,'1.152','.267'),(26,'1.166','.284')]:
 B=q(cut);pressure=q('.25342')**2
 lt(str(d+1)+' coupled D*B4 endpoint',(d+B)*pressure*B*B-B**4,q(D)*B**4)
 lt(str(d+1)+' coupled D*B4 decreasing',pressure*(2*d+3*B)-4*B*B,0)


# Coordinate drift recurrence constants used in every frame moment estimate.
prod=q(1)
for i in range(1,9):
 prod=prod*(2*i-1)/(1-q('.254')**2/(4*(2*i-1)))
 if i in [2,4,8]:lt('coordinate moment '+str(2*i),prod,{2:'3.08',4:'112',8:'2094546'}[i])

lt('V198 skew norm',(q('2.054')-q('.517'))*q('.212')/4+q('.1368')*q('2.165')/q('.837'),'.436')
gt('V198 inverse pairing floor',1/(1+(q('.436')/q('.3829'))**2),'.43')
lt('V200 skew norm',q('1.58')*q('.224')/4+q('.14')*q('2.225')/q('.829'),'.465')
gt('V200 inverse pairing floor',1/(1+(q('.465')/q('.4268'))**2),'.45')
gt('V190 t coefficient',q('.493')-q('.096')*q('1.10')*q('2.09'),'.272')
gt('V190 v coefficient',q('.983')-q('.191')*q('1.418')/(4*q('.272')),'.734')
for tt,coef in [('.191','1.10'),('.207','1.11'),('.198','1.11'),('.212','1.11')]:lt('inverse norm affine chord '+tt,1+q(tt)/(2*q('.983')),coef)
gt('V194 curvature lower M coefficient',q('.04965').root()/q('.73'),'.305')
for tag,m,v,c,t0,width,ta,va in [('V196','.511','.0482','.1244','.198','1.575','.412','.793'),('V198','.517','.04658','.1368','.212','1.537','.393','.775')]:
 gt(tag+' t coefficient',quad_min(q(v),-q('1.11')*q(c),q(m)),ta)
 gt(tag+' v coefficient',q('.983')-q(t0)*q(width)/(4*q(ta)),va)
for tag,cap,ss in [('V192','.225','.852'),('V194','.241','.841'),('V196','.233','.847'),('V198','.247','.837'),('V200','.260','.829'),('V202n24','.271','.822'),('V202n25','.281','.815'),('V206n26','.264','.826'),('V206n27','.273','.820')]:gt(tag+' covariance Sigma floor',1-(1-q('.25083')/q('.73'))*q(cap),ss)

print(json.dumps({'checks':len(checks),'exact_positive_margins':checks},indent=2))
