from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
def sqrtup(x):return F(isqrt(x.numerator*10**60//x.denominator)+1,10**30)
# R215 scalar completion, rounded outward in the one radical coefficient.
p=q('.262');A=q('.30');r=q('2.5')/(18*A);h=q('.2007')/(18*A)
J=h+p*p*A*(9/q('1.6725')-1)+q('.055')*(1-r)-q('.056')
alpha=p*p*A*q('13.5')/q('1.6725')-q('.055')*r+q('.037')-q('2.75')*q('.056')
beta=-q('.89')*p*q('.340')+(q('.055')*r+q('.056')*q('1.75'))*sqrtup(F(2))
gamma=h+q('1.237')*p*q('.340');delta=r*(1-q('.055')/2)-q('.375')*q('.056')
assert alpha>0 and delta-beta*beta/(4*alpha)>0
DC=(A+q('.056')*q('.00189')/q('.2591')**2)/(1-r)
LC=(J+gamma*gamma/(4*delta-beta*beta/alpha))/(1-r)
print('R215 completed coefficients',float(DC),float(LC));assert DC<q('.562') and LC<q('.219')
assert q('.562')/(1-q('.219')*q('.857'))<q('.692')
print('R215 T/D',float(q('.562')/(1-q('.219')*q('.857'))))
# B213 denominator/gain: actual new bound supplies the third V228 row.
assert q('.692')<q('.693') and q('.270')<q('.283') and q('.2005')<q('.201')
for a,d in [('.19705',29),('.19453',30),('.19211',31),('.18979',32),('.18755',33),('.1854',34)]:
 a=q(a);margin=q('.2495')-a-q('.295')*(d*a*a+p*a-1)
 print('V226a lower a',d,float(a),float(margin));assert margin>0
# The charge ceilings and all full-tail p>=1 losses are strict rational controls.
vals=[('n16-20',q('.68')*q('1.2')+q('.018')+q('1.623')*q('.61')*q('1.096')+q('.429')*q('1.2')*q('.61')+(q('.35')+q('8.69')+q('2.714')**2/4)/q('4.6'),q('5.103')-q('.268')),
 ('n21-25',q('.76')*q('1.031')+q('.039')+q('2.074')*q('.61')*q('1.016')+q('.161')/q('.295')*q('.61')*q('1.031')+(q('.35')+q('10.85')+q('2.944')**2/4)/q('4.6'),q('6.666')-q('.359')),
 ('n26-29',q('.84')*q('.963')+q('.048')+q('2.475')*q('.61')*q('.982')+q('.199')/q('.271')*q('.61')*q('.963')+(q('.30')+13+q('3.094')**2/4)/q('4.6'),q('8.440')-q('.425'))]
for name,loss,gain in vals:
 print('tail',name,'loss',float(loss),'gain',float(gain));assert loss<gain
# Globally fixed skew shift for low-support negative sectors, quadratic lower bound.
# .71(.2/1.345 + x + 3*1.16*x²/8) - 1.2(x-.12)>0 on all real x.
a=q('.71')*3*q('1.16')/8;bb=q('.71')-q('1.2');cc=q('.71')*q('.2')/q('1.345')+q('1.2')*q('.12')
assert cc-bb*bb/(4*a)>0
print('V225b skew domination lower margin',float(cc-bb*bb/(4*a)))
def quadratic(fn):
    c=fn(F(0));v=fn(F(1));u=fn(F(-1));return (v+u)/2-c,(v-u)/2,c
def qmin(fn):
    a,b,c=quadratic(fn);assert a>0;return c-b*b/(4*a)
# Final inverse accretivity polynomials of V218, including global curvature.
for coeff,x0 in [(['.50233','-.14273','.07248','-.00978','.00325'],'1.11'),(['.46684','-.12728','.07826','-.01014','.00408'],'.895')]:
    cs=list(map(q,coeff));x0=q(x0)
    second_min=2*cs[2]-(6*cs[3])**2/(48*cs[4]);assert second_min>q('.12')
    val=sum(c*x0**i for i,c in enumerate(cs));slope=sum(i*c*x0**(i-1) for i,c in enumerate(cs) if i)
    lower=val-slope*slope/(2*q('.12'));assert lower>1/q('2.46')
    print('V218 inverse quartic floor',float(lower))
# V224's three final noncommuting-metric real-part tests.
g=q('.02209');sigma=q('.611')
for S,D in [(q('1.08'),lambda z:q('1.70')*z),(q('1.165'),lambda z:q('.033')),(q('1.525'),lambda z:q('.14'))]:
    def f(z):return (q('.157')+q('.750')*D(z))**2-q('2.49')*(g-sigma*z)*S*(q('.322')+q('2.94')*D(z)+z/q('.0379'))
    m=qmin(f);print('V224 inverse metric quadratic',float(m));assert m>0
for t0 in [q('.562'),q('2.88')]:
    def f(r):return q('1.53')*(1+q('2.1')*r)*(t0-q('1.94'))**2+(1+1/q('.53'))*q('2.49')*(g-r)*(q('.322')+q('2.94')*(t0-q('.562'))+r/q('.0231'))/q('.810')**2
    aa,bb,cc=quadratic(f);vals=[f(F(0)),f(g)]
    if aa<0 and 0<=-bb/(2*aa)<=g:vals.append(f(-bb/(2*aa)))
    maximum=max(vals);print('V224 centered norm square',float(maximum));assert maximum<q('1.76')**2
