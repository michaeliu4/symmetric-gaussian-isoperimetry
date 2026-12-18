"""Remaining short-support join and G054 scalar algebra, exact rationals."""
from independent_radial import R,x,q,bern
from fractions import Fraction
# S066 all-rank short support also covers [.77,.78] by the p0 chord.
y=x;P=1+q('.127')*y-q('.006')*y*y+q('.03656')*y**3-q('.01376')*y**4;Q=P+2*y*P.diff(x);D=P-(Q-1).quo(x)
M=1+y/3+y*y/15+y**3/105+y**4/945+y**5/8600;hi=q('1.38')**2
for f,bnd in [(P,1),(Q,1),(D,q('.61'))]:assert min(bern(f.compose(x,hi*x),4))>=bnd
for b,p in [('.77','.77124'),('.78','.7632')]:
 poly=4*Q*D-(q(b)*P+q(p)*M)**2
 vals=[]
 for l,h in [(0,1),(1,hi)]:
  m=min(bern(poly.compose(x,q(l)+(q(h)-q(l))*x),10));assert m>0;vals.append(float(m))
 print('short join',b,vals,flush=True)
# G054 r0 rational lower bound at V=0.
d=x;poly=q('.8765')+q('.1')*d-(q('.3537')-q('.08')*d)*(3-(q('1.035')-d)**2/2)
for j in range(20):
 l=q('.195')*j/20;h=q('.195')*(j+1)/20;assert min(bern(poly.compose(x,l+(h-l)*x),3))>0
assert (q('.129')+q('.3381')/2)/q('2.648')>q('.11')
# G054 V <= .8D and S056 anisotropy constants over the whole rectangle.
assert q('1.932')**2/(4+q('1.932')**2)*(4/q('1.919')-2*q('.877')/q('1.932')**2)<q('.8')
assert 4/q('1.919')-2*q('.877')/q('1.932')**2<q('1.62')
assert 1+4/q('1.932')**2>2
# R54 second divided difference and current price.
def dfact(n):
 z=1
 for j in range(1,n+1,2):z*=j
 return z
assert sum(q(j-1)*q('3.54')**(j-2)/dfact(2*j+3) for j in range(2,7))>q('.022')
assert q('.19')*q('.896')+q('.022')*q('.896')**3>q('.039') and 2*q('.022')*q('.896')>q('.039')
# Elementary derivative sign inequalities used in R49/R51 moment comparisons.
assert q('.5552')*q('1.8237')-q('.466')-2*q('.132')>0
assert q('.28')*q('.174')-q('.456')*2*q('.48896')**2*q('1.834')+q('.334')<0
assert -q('.026')*q('.48474')**2*q('1.7719')+q('.00959')*q('.57')+q('.104')*q('.101')/q('1.7719')**3<0
assert q('.28')*q('.225')-q('.83')*q('1.78')**2/(4+q('1.78')**2)<0
w=q('.48106');u=q('1.7265');assert 8*w-8*w*w*u*u-w*w*u**4<0
print('FINAL SUPPORT EDGES PASS',flush=True)
