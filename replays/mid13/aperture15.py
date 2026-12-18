"""Independent exact arithmetic for R296/R298 translated apertures."""
from fractions import Fraction as Q
from math import isqrt
def q(x):return Q(str(x))
def sqrt(x,up=False):
 d=10**25;return Q(isqrt(x.numerator*d*d//x.denominator)+int(up),d)
lo,hi=q('.2591'),q('.262')
def data(d,h,A,t,k,G,lam=None,bl=lo):
 h,A,t,k,G=map(q,[h,A,t,k,G]);e=A*A;B=hi/h
 sm=d+bl/h-1/h**2;sp=d+hi/A-1/A**2
 c=bl/A*(1/G+(2/G-1+1/B)*(bl/G)**2/q('1.018'))
 am,ap=q('.972')*h,q('.972')*A;jm=t*am/(1+am);jp=t*ap/(1+ap)
 if lam is None:
  DD=2-(B+2*sp)*e;U=(2*B+e)/DD;V=(2*d*e+4+2*e*(1+sp))/DD;J=1
 else:
  DD=2-e*(B+q(lam)*sp);U=B/DD;V=(d*e+q('2.65'))/DD
  J=1+2*k*e/(DD*(1-ap)*(1+jm)**2*(1+c*am))
 inner=(2*t+t*jm)*c/(1+ap)-t*t*((d+1)*(1-c)/sm-1)/(1+am)-k*e*U
 assert DD>0 and sm>0 and (d+1)*(1-c)>sm
 if t:assert inner>0
 w=(c+inner/(1+jp)**2)/(1+c*ap)/J
 z=(e*c+((2*t+t*jp)*e/(1+am)+k*e*V)/(1+jm)**2)/(1+c*am)/J
 assert h/q('.715')>z
 return dict(d=d,h=h,A=A,e=e,B=B,sm=sm,sp=sp,c=c,w=w,z=z,am=am,DD=DD)
def clock(v,l=0,x=q('.2581')):
 h,sm,w,z=[v[k] for k in ['h','sm','w','z']];l=q(l)
 out=[w+(h/om-z)*l-(x-h)*(1+hi/om-q('.93')*(x-h))/(h**3*sm) for om in [q('.690'),q('.715')]]
 assert min(out)>0
 return min(out)
def hinge(v,l,pmin):
 d,h,A,e,B,sm,sp,w,z,am=[v[k] for k in ['d','h','A','e','B','sm','sp','w','z','am']];l,pmin=q(l),q(pmin)
 J=(8*l+q('2.02')*sp+e*(4*sp+2*(B-1)**2)*l/2)/(2+h*h*(1+sm))
 P=4+q('2.02')*(1-(1-hi*A)**2/(d*e))+2*(1-lo*h)*J/d
 H=sqrt(l*sp/8,True)+l/4;U0=e*l/q('.96');H12=(sp*U0+q('.24')*l/q('.96')+2*sp*U0**2)/q('.88')
 # Enclose the three f(p) values outward before constructing hinge slopes.
 def f(p):
  low=sqrt(q('1.2'))-sqrt(p,True);up=sqrt(q('1.2'),True)-sqrt(p)
  return low*low/am,up*up/am
 f1l,f1u=f(q(1));f8l,f8u=f(q('.88'));fpl,fpu=f(pmin)
 vv=(f8u-f1l)/q('.12');vvlo=(f8l-f1u)/q('.12')
 v2=(fpu-f8l)/(q('.88')-pmin)-vvlo
 assert vv>0 and v2>0 and q('1.2')*z>h*h
 margin=q('1.2')*(w-z*l)-f1u-e*(vv*H+v2*H12)+h*h*l-sqrt(P*l,True)/2
 assert margin>0
 return margin

R296=[['.243','.240','.2386',None,'.22',None],['.241','.237','.2354',None,'.24',None],['.239','.234','.2324',None,'.26',None],['.2372','.231','.2294','.2288','.28','.30'],['.2385','.229','.2265','.2259','.28','.31']]
for d,row in zip(range(20,25),R296):
 A='.2581'
 for step,h in enumerate(row[:4]):
  if h is None:continue
  t,k,G=[(0,'.328','2.13'),('.30','.60','2.10'),('.30','.60','2.10'),('.40','.72','2.09')][step]
  v=data(d,h,A,t,k,G);l=0 if step<2 else row[step+2]
  if step>=2:print('R296 hinge',d,step+1,float(hinge(v,l,'.25')))
  print('R296 clock',d,step+1,float(clock(v,l)))
  A=h

for d,Afinal in zip(range(25,29),['.226','.224','.222','.221']):
 for A,h,t,k,G,lam in [('.2581','.233',0,'.328','2.13','1.52'),('.233',Afinal,'.30','.60','2.10','1.45')]:
  v=data(d,h,A,t,k,G,lam);assert q('.48')<v['c']<q('.61')
  if lam=='1.45':assert v['c']>q('.54')
  print('R298 preliminary',d,h,float(clock(v)))

rows=[(25,'.226','.22306','.315'),(26,'.224','.2203','.340'),(26,'.2203','.21952','.375'),(27,'.222','.21725','.365'),(27,'.21725','.21619','.420'),(28,'.221','.2144','.375'),(28,'.2144','.2136','.450'),(28,'.2136','.21296','.460')]
for d,A,h,lstar in rows:
 branches=[(lo,q('.2581'))] if d<27 else [(lo,q('.2569')),(q('.2615'),q('.2581'))]
 for bl,x in branches:
  for G,l in [('2.070',lstar),('2.080','.55'),('2.101','1')]:
   v=data(d,h,A,'.70','1.20',G,'1.45',bl);assert q('.54')<v['c']<q('.61')
   assert q('.206')<=v['am'] and q('.972')*q(A)<=q('.220')
   print('R298 final',d,h,str(bl),G,float(clock(v,l,x)))
   if G=='2.070':print('R298 hinge',d,h,str(bl),float(hinge(v,l,'.18')))
