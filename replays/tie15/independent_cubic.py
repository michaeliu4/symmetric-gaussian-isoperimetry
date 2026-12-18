from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
def sqrtbounds(x):
    z=isqrt(x.numerator*10**60//x.denominator);return F(z,10**30),F(z+1,10**30)
p=q('.262');b=q('.2591')
rows=[
 ('S98zzzy-1',35,'.230','.490','.74','.745','.948',3,'.604','.306','.857'),
 ('S98zzzy-2',35,'.222','.491','.71','.745','.948',3,'.604','.300','.857'),
 ('S98zzzz-1',34,'.240','.490','.751','.745','.948',1+1/q('.576'),'.604','.307','.857'),
 ('S98zzzz-2',34,'.232','.491','.723','.650','.948',1+1/q('.576'),'.604','.301','.840'),
 ('S99a-1',33,'.254','.490','.762','.721','.956',1+1/q('.582'),'.604','.303','.857'),
 ('S99a-2',33,'.238','.4915','.738','.644','.961',1+1/q('.582'),'.604','.297','.830'),
 ('S99b-1',29,'.229','.490','.808','.721','.948',1+1/q('.588'),'.562','.219','.857'),
 ('S99b-2',29,'.2175','.492','.778','.605','.956',1+1/q('.588'),'.562','.219','.857')]
for name,d,K,g,Y,c,eta,m,t,j,ratio in rows:
    K,g,Y,c,eta,t,j,ratio=map(q,[K,g,Y,c,eta,t,j,ratio])
    m=F(m);yl,yu=[(x-1)/(2*d) for x in sqrtbounds(1+4*d*(1+K)/b**2)]
    assert b*b*(d*yl*yl+yl)<1+K<b*b*(d*yu*yu+yu)
    Q=(1-p*p*g)*(1-p*c);h=b*c*g
    den=Q*eta-m*h*p*p*(Y/g)**2;assert den>0
    e=t/(1/ratio-j)
    def u(l):return m*p*p*(t+(j-Q)*l-h*(1-p*p*l))/den
    def f(l):return g/yu-p*p*l-u(l)
    def H(l):return (1/yl-b*b-d*b*b*g)*(t+j*l-g+g*p*p*l+(2*yu-g)*u(l))
    assert min(u(0),u(e),f(0),f(e),H(0),H(e))>0
    ctr=[K*f(0)**2-H(0),K*f(0)*f(e)-(H(0)+H(e))/2,K*f(e)**2-H(e)]
    assert min(ctr)>0
    print(name,'den',float(den),'y',float(yl),float(yu),'controls',*[float(x) for x in ctr],flush=True)
    if name.endswith('-2'):
        price=q({'S98zzzy-2':'.298','S98zzzz-2':'.271','S99a-2':'.250','S99b-2':'.225'}[name])
        margin=q('.2495')-b*yu-price*K
        assert margin>0;print('price margin',float(margin),flush=True)
# B209 uses a different inverse defect; independently test its four controls.
for K,g,c,j in [('.245','.484','1.07','.307'),('.219','.487','.94','.301'),('.198','.489','.78','.297'),('.185','.490','.68','.295')]:
    K,g,c,j=map(q,[K,g,c,j]);w=1/(1-p*c);e=q('.604')/(1/w-j)
    yl,yu=[(x-1)/78 for x in sqrtbounds(1+156*(1+K)/b**2)]
    def u(l):return 3*p*p/q('.945')*(w*(q('.604')+j*l)-l)
    def f(l):return g/yu-p*p*l-u(l)
    def H(l):return (1/yl-b*b-39*b*b*g)*(q('.604')+j*l-g+g*p*p*l+(2*yu-g)*u(l))
    ctr=[K*f(0)**2-H(0),K*f(0)*f(e)-(H(0)+H(e))/2,K*f(e)**2-H(e)]
    assert min(ctr)>0;print('S98zzzx',float(K),'controls',*[float(x) for x in ctr],flush=True)
print('All 36 cubic controls passed')
