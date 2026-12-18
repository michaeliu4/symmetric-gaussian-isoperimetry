from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
def rt(x,up=True):
 den=10**30;return F(isqrt(x.numerator*den*den//x.denominator)+int(up),den)
l,P=q('.25083'),q('.25342')
def root(N):return (rt(4*N*(1-N)+P*P*N*N)+P*N)/2
def cov(d,B,ss,e,c,A):
 den=2-(B+2*ss)*e
 U=(2*B+e)/den;V=(2*d*e+4+2*e*(1+ss))/den
 w=(c-q('.445')*e*U)/(1+c*A);z=e*(c+q('.445')*V)/(1+c*A)
 return U,V,w,z
for name,d,B,ss,e,G,c,A,pref,amin,wt,zt,inter,slope in [
 ('n18',17,'1.081','2','.0625','2.071','.495','.25','1.757',None,'.407','.124','.502','.243'),
 ('n19',18,'1.108','3','.0625','2.076','.494','.25','1.6942','.22876','.4034','.135','.4797','.2108'),
 ('n20 first',19,'1.138','4','.0625','2.080','.494','.25','1.629','.22284','.3991','.1489','.456','.176'),
 ('n20 second',19,'1.138','2.75','.05797','2.070','.515','.241','1.629','.22284','.4249','.1209','.485','.210')]:
 B,ss,e,G,c,A,pref,wt,zt,inter,slope=map(q,[B,ss,e,G,c,A,pref,wt,zt,inter,slope])
 amin=(rt(P*P+4*d,False)-P)/(2*d) if amin is None else q(amin)
 mean=l/A*(1/G+(2/G-1+1/B)*(l/G)**2/q('1.017'))
 assert mean>c
 U,V,w,z=cov(d,B,ss,e,c,A)
 assert w>wt and z<zt and pref*q('.597')*wt/(P+q('.597'))>inter
 assert pref*(amin-q('.76')*zt)/(P+q('.76'))>slope
 print(name,'U/V/w/z',*[float(x) for x in [U,V,w,z]])

# n18 packet, using the already verified stronger R279 normal/width bounds.
S18=2/q('1.502');lS18=2*q('.926')/(q('1.502')+q('.243')*q('.926'))
assert S18<q('1.35') and lS18<q('1.08') and 1/(18-q('1.35'))<q('.0602')
assert q('.0602')*q('1.35')<q('.082') and lS18*q('.0602')**2/2<q('.002')
amin18=(rt(P*P+68,False)-P)/34
assert root(q('.175'))/amin18<q('1.911') and q('1.53')*amin18>q('.26')
assert 1-(1-l/q('.73'))*q('.175')>q('.852')
assert l/rt(q('.0602'))/(2+P*rt(q('.0602'))+lS18*q('.0602')**2)>q('.493')
Gamma=P*P*q('.88')*q('.082')/((1-q('.73')*P)*(1-P*rt(q('.0602')))**2)
assert Gamma<q('.0065') and Gamma/(2*q('.998')*(1-rt(q('.73')*P/(2*q('.998'))))**2)<q('.0069')
print('n18 S/lS/Gamma',float(S18),float(lS18),float(Gamma))

# n19 packet: retain eps*S<.12 (not the exceptional script's relaxed .122).
S19=3/q('1.4797');lS19=3*q('.973')/(q('1.4797')+q('.2108')*q('.973'))
assert S19<q('2.02744') and lS19<q('1.733')
assert 1/(18+4*l-S19)<q('.05892')
assert q('.05892')*q('2.02744')<q('.12') and q('.88')*q('.05892')*q('2.02744')<q('.10513')
assert rt(q('.05892'))/l<q('.9682')
assert root(q('.198'))/q('.22876')<q('1.938') and q('1.475')*q('.22876')>q('.3019')
assert 1-q('.220')+l*l/q('2.076')*(1+2*q('.220'))>q('.8236')
print('n19 S/lS/epsS',float(S19),float(lS19),float(q('.05892')*q('2.02744')))

# n20 two-pass transitions and final moment packet.
Sfirst=4/q('1.456');lSfirst=4*q('1.026')/(q('1.456')+q('.176')*q('1.026'))
assert Sfirst<q('2.75') and lSfirst<q('2.51')
assert 1/(19+4*l-q('2.75'))<q('.05797')
assert l/rt(q('.05797'))>q('1.041')
assert 2+P*rt(q('.05797'))+q('.05797')**2*q('2.51')<q('2.070')
S20=4/q('1.485');assert S20<q('2.694') and 1/(19+q('1.041')-q('2.694'))<q('.0577')
D20=q('.0577')*q('2.694');assert D20<q('.156') and q('.88')*D20<q('.137')
assert rt(q('.0577'))/l<q('.958') and 1/q('.958')>q('1.043')
assert q('1.026')*q('2.1')/2<q('1.10') and 2*q('.919')/(q('1.485')+q('.210')*q('.919'))<q('1.10')
assert q('.792')*P*P*(19+q('1.138')-q('2.1'))<q('.919')
assert root(q('.217'))/q('.22284')<q('2.067') and q('1.043')/q('2.070')>q('.503')
assert 1-(1-l/q('.73'))*q('.241')>q('.841')
Gamma20=P*P*q('.137')/((1-q('.73')*P)*(1-q('.061'))**2)
assert Gamma20<q('.01225') and Gamma20/(2*q('.996')*(1-rt(q('.73')*P/(2*q('.996'))))**2)<q('.0128')
assert q('.22284')*q('1.435')>q('.28')
print('n20 S/D/T/Gamma',*[float(x) for x in [S20,D20,q('.88')*D20,Gamma20]])
