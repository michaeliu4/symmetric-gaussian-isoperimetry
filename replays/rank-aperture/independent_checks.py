"""Short exact checks of R195's scalar interfaces; not the long derivative jobs."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path

def q(s): return F(str(s))
records=[]
def positive(name, x):
    assert x>0, (name, x)
    records.append({'name':name,'exact_margin':str(x),'decimal':float(x)})
def nonnegative(name, x):
    assert x>=0, (name,x)
    records.append({'name':name,'exact_margin':str(x),'decimal':float(x),'nonnegative_suffices':True})
def root(x):
    assert x>=0
    scale=10**35
    k=isqrt(x.numerator*scale*scale//x.denominator)
    lo,hi=F(k,scale),F(k+1,scale)
    assert lo*lo<=x<hi*hi
    return lo,hi

# R195 cancellation and the untested coefficient on the hypothesized rank.
p=q('.254'); U=q('1.34'); i=q('.14'); v=q('.155'); xi=q('.095')
c=2*(1+xi)/q('1.6825')
den=1-q('1.915')*c*p*p/(4*v)
positive('lambda denominator',den)
lam=(U+q('1.915')*c*(U+i))/den
J0=U+i+lam*p*p/(4*v);J1=c*J0
alpha=lam/(4*(q('3.2')*J1-2*U))
assert U+q('1.915')*J1==lam
assert 2*U+lam/(4*alpha)==q('3.2')*J1
rows=[('.64','.69','.39','5.5'),('.69','.71','.595','5.37'),
      ('.71','.73','.689','4.38'),('.73','.75','.772','4.15'),
      ('.75','.77','.848','4.04'),('.77','.79','.938','4.20'),
      ('.79','.805','1.03','4.31'),('.805','.84','1.114','5.15')]
for lo,hi,g0,g1 in rows:
    lo,hi,g0,g1=map(q,(lo,hi,g0,g1));dJ=2-U*p*p*hi
    positive('rank coefficient '+str(lo),1-(g0+g1*(hi-lo))*p*p*lam*alpha/dJ)

# No field/derivative conclusion is used for these geometric restrictions.
bmax=q('.25342')
positive('a>.14 from defect and d<=47',1-47*q('.14')**2-bmax*q('.14'))
positive('x>.14 from d<=47',1-47*q('.14')**2)
positive('a<.22039 directly for d>=27',27*q('.22039')**2-q('1.302'))
positive('first R292 y transition',q('.201')-q('.79')*bmax)
positive('second R292 y transition',q('.205')-q('.805')*bmax)
for dim,a,M in [(29,'.21124','1.294'),(28,'.21429','1.28571'),
                (27,'.21727','1.27453'),(26,'.22039','1.26284')]:
    positive('integer descent '+str(dim),dim*q(a)**2-q(M))
for dim,M in [(28,'1.28571'),(27,'1.27453'),(26,'1.26284')]:
    M=q(M); threshold=bmax*(q('.84')+(q('1.291')-M)/q('.95'))
    positive('rank threshold above .84 '+str(dim),M/dim-(q('.84')*bmax)**2)
    positive('affine roof contradiction '+str(dim),M/dim-threshold**2)

# R184 later tiers remain below the continued .84-line and below the
# relaxed affine ceiling used by T203/T204, at all segment endpoints.
tiers=[('.84','.87','1.291','-.95'),('.87','.90','1.256','-1.35'),
       ('.90','.98614','1.207','-1.80')]
for lo,hi,base,slope in tiers:
    lo,hi,base,slope=map(q,(lo,hi,base,slope))
    for y in (lo,hi):
        roof=base+slope*(y-lo)
        assert roof<=q('1.291')-q('.95')*(y-q('.84'))
        nonnegative('T203 relaxed roof '+str(y),q('1.2155')-q('1.885')*(y-q('.90'))-roof)
positive('T203 roof below .84 is redundant',q('1.2155')-q('1.885')*(q('.84')-q('.90'))-q('1.302'))

# Cauchy support caps, including the already identified printed .729 error.
A=q('.217');M=q('1.302')
def slot(z):
    z=q(z);lo,hi=root((M-A*A)*(M-z*z))
    return (A*z+lo)/M,(A*z+hi)/M
p925=slot('.925');p960=slot('.96')
positive('printed .729 bound is false',p925[0]-q('.729'))
positive('corrected .72901 bound',q('.72901')-p925[1])
positive('mixed .73 bound',q('.73')-p925[1])
positive('pure .691 bound',q('.691')-p960[1])
# Precap v<.85 using a<=.25, followed by negativity of the tier derivative.
positive('v<.85 from z>=.83',(q('.83')-q('.25')*q('.85'))**2-(M-q('.25')**2)*(1-q('.85')**2))
positive('decreasing a-dependent support bound',(q('1.885')/(2*bmax)+A)**2*(1-q('.85')**2)-q('.85')**2*M)
for z,cap in [('.925','.510'),('.96','.452')]:
    z,cap=map(q,(z,cap));W=1-z*z/M
    upper=q('.25')*q('1.125')/z+W*root(W)[1]
    positive('angular cap '+str(z),cap-upper)
positive('z<1.142',q('1.142')**2-M)
coef=q('.33')*q('.73')**2/q('.55')**3
g=lambda t:coef*(t-q('.18'))**3
positive('pure hinge .099',q('.099')-q('.691')*g(q('.691'))-q('.00146'))
t=q('.73')
positive('hinge derivative below .88',q('.88')-coef*(t-q('.18'))**2*(4*t-q('.18')))
# -p_*'(.96)<1.2; square only after checking both sides positive.
rhs=M*q('1.2')+A
positive('pstar endpoint slope',rhs*rhs*(M-q('.96')**2)-(M-A*A)*q('.96')**2)
positive('hinge price within support reserve',q('2.4')*q('.925')-q('1.065')*q('1.056'))

# T204 singleton/cubature seed enclosures; no derivative programs rerun.
positive('pure R>.103',(1-q('.712')**2)/46-q('.103')**2)
positive('pure p>45*.075^2',(1-45*q('.075')**2)**3-2*q('.452')**2)
pmix=1-q('.50')**2-q('.73')**2
positive('mixed p>45*.069^2',pmix-45*q('.069')**2)
positive('pure h<.28',q('.28')*(q('.96')/q('.25')-q('.28')/4)-1)
positive('mixed h<.29',q('.29')*(q('.925')/q('.25')-q('.29')/4)-1)
positive('mixed low cubature weight >1',pmix-q('.29')**2)
positive('pure low cubature weight >1',45*q('.075')**2-q('.28')**2)
# .04+.34t^2-t^3=(.5-t)(t^2+.16t+.08)>=0 on [0,.5].
assert q('.5')*q('.16')==q('.08')
assert q('.5')-q('.16')==q('.34')
assert q('.5')*q('.08')==q('.04')
out={'checks':len(records),'records':records,
     'pstar_925':[str(t) for t in p925],'pstar_960':[str(t) for t in p960],
     'identities':['T coefficient cancellation','z coefficient cancellation','R>=.34 polynomial factorization']}
Path('independent-results.json').write_text(json.dumps(out,indent=2)+'\n')
for r in records:print(r['name'],r['decimal'])
print('PASS',len(records),'rational/enclosed signs and 3 exact identities')
