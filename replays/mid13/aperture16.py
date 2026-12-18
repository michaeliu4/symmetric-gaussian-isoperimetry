from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
def rt(x,up=True):
 den=10**30;return F(isqrt(x.numerator*den*den//x.denominator)+int(up),den)
l,P=q('.25083'),q('.25342')
def froot(N):return (rt(4*N*(1-N)+P*P*N*N)+P*N)/2
def recip(G,L,cn=q('.73')):return G/(2*(1-L/2)*(1-rt(cn*P/(2-L)))**2)
def cayley(d,ss,e,A,G,B,cost=q('.328')):
 den=2-(B+2*ss)*e
 c=l/A*(1/G+(2/G-1+1/B)*(l/G)**2/q('1.017'))
 U=(2*B+e)/den;V=(2*d*e+4+2*e*(1+ss))/den
 w=(c-cost*e*U)/(1+c*A);z=e*(c+cost*V)/(1+c*A)
 assert den>0;return c,U,V,w,z

# R280's common simultaneous inverse/exterior prices.
eta=q('.929');c=q('.73')
be=q('.612')*P*P/(eta*(1-c*P));ga=q('.332')/(eta*(1-c*P))-(1-eta)/eta
assert be<q('.052') and ga<q('.37')
assert P*(P+q('.597'))/(q('.471')*eta*q('.597'))<q('.826')
assert l/(q('.471')*eta*q('.76'))+(1-eta)/eta>q('.82')
assert P*P*q('.870')*q('.88')<q('.04917') and P*P*q('.390')*q('.88')<q('.02205')
assert (P+q('.76'))/(1+q('.471')*q('.76')*(1+eta*q('.37'))/P)<q('.350')

# R280 d20 first pass, S98zzzg d21 two passes, R284 d22 two passes.
for name,d,Nminus,pref,h,rows in [
 ('R280',20,5,'1.791','.2374',[(5,'.0625','.25','2.080','1.068','.494','1.681','5.55','.409','.129')]),
 ('S98zzzg',21,6,'1.764','.2347',[(6,'.0625','.25','2.072','1.08','.497','1.880','6.343','.407','.144'),('4.25','.0557','.236','2.068','1.08','.527','1.512','4.73','.444','.104')]),
 ('R284',22,7,'1.738','.2324',[(7,'.0625','.25','2.074','1.091','.496','2.124','7.334','.402','.162'),('4.71',q('.234')**2,'.234','2.066','1.091','.532','1.571','4.94','.447','.105')])]:
 h,pref=map(q,[h,pref]);assert 4*h*(1+4*h-P*h)>pref
 for raw in rows:
  ss,e,A,G,B,ct,Ut,Vt,wt,zt=map(q,raw)
  c,U,V,w,z=cayley(d,ss,e,A,G,B)
  assert c>ct and U<Ut and V<Vt and w>wt and z<zt and h>q('.76')*zt and wt>zt*q('.792')*B*B
  Smax=q(Nminus)/(1+pref*q('.597')*wt/q('.851'))
  print(name,'C/U/V/w/z/Smax',*[float(x) for x in [c,U,V,w,z,Smax]])
 assert d+l/h-1/h**2>Smax

# Exact n21/n22/n23 defect splits, with no artificial positive S floor.
for name,d,am,A,split,Lcap,vcap,Gcap,Mfloor in [('n21',20,'.21736','.2374','.23156','.00646','1.125','.0103','.511'),('n22',21,'.21226','.2347','.22842','.007553','1.39','.0118','.517')]:
 am,A,t,Lcap,vcap,Gcap,Mfloor=map(q,[am,A,split,Lcap,vcap,Gcap,Mfloor]);D=d*A*A+P*A-1
 low=q('.04917')*(d*t*t+P*t-1);high=max(q('.02205')*D,q('.350')*(q('.25')-t))
 # Equality of a rounded cap is allowed: the exterior inequality itself is strict.
 assert low<=Lcap and high<=Lcap and Lcap/(2*t**4)<vcap
 if name=='n21':points=[am,q('.25')]
 else:
  assert q('.052')*(d*q('.23')**2+P*q('.23')-1)+q('.37')*Lcap<q('.0116');points=[q('.23'),A]
 G=max(q('.62')*q('.052')*(d*x*x+P*x-1)+q('.38')*q('.826')*(q('.25')-x) for x in points)
 assert G<Gcap and (l/A)/(2+P*A+Lcap)>Mfloor
 print(name,'Lambda/variance/Gamma',float(max(low,high)),float(Lcap/(2*t**4)),float(G))
assert froot(q('.247'))<q('.465') and 1-q('.247')*(1-l/q('.73'))>q('.837')
assert recip(q('.0118'),q('.008'))<q('.0124')

# R284 and R285/286's stronger trace combination and logarithmic Lambda split.
def pressure(h,eta=q('.938')):
 om=q('.735');return h*(P+om*(1-q('.90')*h))/(1+(q('.471')/P)*(1+eta*q('.37'))*om)
for n,am,A,t,Lcap,Gcap,vcap in [(23,'.21367','.2324','.2252','.00850','.01330','1.653'),(24,'.20984','.2264','.22228','.00949','.01446','1.945'),(25,'.20620','.2237','.21948','.01043','.01591','2.250')]:
 d=n-1;am,A,t,Lcap,Gcap,vcap=map(q,[am,A,t,Lcap,Gcap,vcap])
 assert (1-A*P)**2*(1+q('.465')*l*l)**2>q('.938')
 low=q('.04917')*(d*t*t+P*t-1)
 upper=max(q('.02205')*(d*A*A+P*A-1),pressure(q('.25')-t))
 assert low<Lcap and upper<Lcap and Lcap/(2*t**4)<vcap
 G=max(q('.68')*q('.0515')*(d*x*x+P*x-1)+q('.32')*q('.818')*(q('.25')-x) for x in [am,A])
 assert G<Gcap
 print('R284/285',n,'Lambda/Gamma/vS',float(max(low,upper)),float(G),float(Lcap/(2*t**4)))

# Translated Cayley row at a known interval, with damping alpha only.
def shifted(d,h,A,t,k,damper):
 h,A,t,k,damper=map(q,[h,A,t,k,damper]);e=A*A;B=P/h;sm=d+l/h-1/h**2;sp=d+P/A-1/A**2
 G=2+P*A+q('.04917')*(d*A*A+P*A-1)
 c,U,V,_,_=cayley(d,sp,e,A,G,B)
 am,ap=damper*h,damper*A;jm=t*am/(1+am);jp=t*ap/(1+ap)
 inn=(2*t+t*jm)*c/(1+ap)-t*t*((d+1)*(1-c)/sm-1)/(1+am)-k*e*U
 assert inn>0 and (d+1)*(1-c)>sm
 w=(c+inn/(1+jp)**2)/(1+c*ap)
 z=(e*c+((2*t+t*jp)*e/(1+am)+k*e*V)/(1+jm)**2)/(1+c*am)
 return d,h,A,e,B,sm,sp,c,w,z,am
def hinge(v,l0,pmin):
 d,h,A,e,B,sm,sp,c,w,z,am=v;l0,pmin=q(l0),q(pmin)
 J=(8*l0+q('2.02')*sp+e*(4*sp+2*(B-1)**2)*l0/2)/(2+h*h*(1+sm))
 PP=4+q('2.02')*(1-(1-P*A)**2/(d*e))+2*(1-l*h)*J/d
 H=rt(l0*sp/8)+l0/4;U=e*l0/q('.96');HH=(sp*U+q('.24')*l0/q('.96')+2*sp*U*U)/q('.88')
 def f(p):return ((rt(q('1.20'),False)-rt(p))**2/am,(rt(q('1.20'))-rt(p,False))**2/am)
 f1l,f1u=f(q(1));f8l,f8u=f(q('.88'));fpl,fpu=f(pmin)
 vv=(f8u-f1l)/q('.12');v2=(fpu-f8l)/(q('.88')-pmin)-(f8l-f1u)/q('.12')
 gap=q('1.20')*(w-z*l0)-f1u-e*(vv*H+v2*HH)+h*h*l0-rt(PP*l0)/2
 assert gap>0 and q('1.20')*z>h*h;return gap
for d,h,A in [(23,'.2264','.2287'),(24,'.2237','.2261')]:
 v=shifted(d,h,A,'.30','.60','1');d,h,A,e,B,sm,sp,c,w,z,am=v
 assert q('.20')<=am<=q('.25')
 Z=q('1.20')*(w-z*q('.20'))-q('.041')-q('2.05')*q('.053')*(rt(q('.20')*q('5.56')/8)+q('.05'))
 assert Z>rt(q('6.02')*q('.20'))/2
 gap=w+(h/q('.735')-z)*q('.20')-(q('.25')-h)*(1+P/q('.680')-q('.90')*(q('.25')-h))/(h**3*sm)
 assert gap>0;print('R285',d+1,float(gap),float(Z))
for name,d,h,A,t,k,dam,l0,pmin,omlo in [('R286',23,'.22573','.2264','.30','.59','.965','.28','.270','.695'),('R286',24,'.22290','.2237','.30','.59','.965','.30','.270','.695'),('R287',25,'.2206','.223','.40','.72','.970','.30','.264','.695'),('R287',25,'.2201','.2206','.40','.72','.970','.32','.264','.695'),('R287',26,'.2179','.2204','.40','.72','.970','.30','.264','.695'),('R287',26,'.2174','.2179','.40','.72','.970','.32','.264','.695')]:
 v=shifted(d,h,A,t,k,dam);d,h,A,e,B,sm,sp,c,w,z,am=v
 gap=min(w+(h/q(om)-z)*q(l0)-(q('.25')-h)*(1+P/q(om)-q('.90')*(q('.25')-h))/(h**3*sm) for om in [omlo,'.735'])
 hg=hinge(v,l0,pmin);assert gap>0
 print(name,d+1,'clock/hinge',float(gap),float(hg))
