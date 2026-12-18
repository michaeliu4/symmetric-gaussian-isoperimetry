"""Exact independent checks for the inverse/Gram interfaces. SymPy for identities only."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json
import sympy as S
q=lambda x:S.Rational(str(x))
z,t,d=S.symbols('z t d')
results={}
def transformed_coefficients(p,lo,hi,deg=4):
    pp=S.Poly(S.expand(p),z)
    res=S.Poly(S.expand(sum(pp.nth(i)*(lo+hi*t)**i*(1+t)**(deg-i) for i in range(deg+1))),t)
    return [res.nth(i) for i in range(deg+1)]
def verify_intervals(label,p,cuts):
    out=[]
    for lo,hi in zip(cuts,cuts[1:]):
        cs=transformed_coefficients(p,q(lo),q(hi));assert min(cs)>0,(label,cs)
        out.append(str(min(cs)))
    results[label]=out;print(label,*map(float,map(S.Rational,out)))
# R245 first-coordinate lower floor, including the larger R296 range.
p=(1+q('.10362')**2*z*z+q('.22')*q('.10362')*z)*(z+q('3.70'))**2-z*(z-q('5.70'))**2
verify_intervals('R245-first-large',p,['0','1.10','14.65'])
p=(1+q('.1217')**2*z*z+q('.2591')*q('.1217')*z)*(z+q('3.70'))**2-z*(z-q('5.70'))**2
verify_intervals('R300-first-expanded',p,['0','1.10','16.20'])
for label,b,m,c,A,r,cut in [('lower','.20','.096','.70','.742','.114','.310'),('higher','.22','.10362','1.10','1.183','.228','.410'),('higher-tight','.22','.10362','1','1.067','.193','.388')]:
    b,m,c,A,r,cut=map(q,[b,m,c,A,r,cut])
    p=m*(1+z*z-b*z)*(A-z+r)**2-z*(1-b*z)*(A-z-r)**2
    verify_intervals('R245-upper-'+label,p,[0,cut,c])
# R193 and R296 apertures, rounded only outwards.
for label,blo,bhi,g,c in [('R193','.25','.25342','.477','.73'),('R296','.2591','.262','.47','1')]:
    blo,bhi,g,c=map(q,[blo,bhi,g,c]);bound=c/(g*blo*(1-bhi*c))
    assert bound<(9 if label=='R193' else q('14.65'))
    results[label+'-zupper']=str(bound);print(label,'z upper',float(bound))
eta193=(1-q('.25342')**2*q('.98614'))**2*(1+q('.465')*q('.25')**2)**2
eta296=(1-q('.240')*q('.262'))**2*(1+q('.47')*q('.2591')**2)**2
assert eta193>q('.929') and eta296>q('.93')
Gamma=q('.262')**2*q('.269')/((1-q('.262'))*q('.93'))
heavy=q('.2591')*(q('.38')-q('.240')*q('.576'))**2/(q('.576')*(1-q('.240')*q('.576')))
assert Gamma<q('.028')<q('.0296')<heavy
print('eta193/296',float(eta193),float(eta296),'Gamma upper',float(Gamma),'heavy lower',float(heavy))
# R296 reuse of the independent drift width bound: positive-series upper f(1.12²).
x=q('1.12')**2;term=S.Rational(1);mean=term
for j in range(1,11):term*=x/(2*j+1);mean+=term
term*=x/23;mean+=2*term
width=q('.38')*(1+(x-q('.2591'))*mean)+3*q('.262')**2/16*(mean-1)**2/x
assert width<q('.982');print('R296 width RHS upper',float(width))
# Chord identity in R193.
v,g,h,lam=S.symbols('v g h lam')
chord=(1-(1-lam*g)*(1-lam*h)/(1-lam*v))/(lam*g*h)-1/v
assert S.cancel(chord-(v-g)*(h-v)/(g*h*v*(1-lam*v)))==0
# R273 terminal polynomial identities; proof uses these only after the geometric field estimate.
D=d+6;sig=16/(d+16);la=1+sig;m=1-sig
A0=2*m/D-3/D**2;B0=m/D**2-2/D**3;c=7/(3*D);rad=(d+15)/3
w=S.Rational(1,16)-A0+B0*(d+2-rad*d/32);v0=1/D-c*la
poly1=S.cancel(672*D**3*(d+16)**2*(w-v0*v0/(4*c)))
r=S.symbols('r');out=S.Poly(S.expand(poly1.subs(d,r+16)),r)
expected=[26763264,22341120,3002192,160644,3855,35]
assert [out.nth(i) for i in range(6)]==expected
for label,J,mult,shift,expected in [('bounded',q('.029')*(d+32),3000,16,[17025024,14835648,1090832,18908,-87]),('rank',S.Rational(5,2),150,40,[55715712,4776336,126904,1075])]:
    FF=sig/16-A0*la+B0*(d+J+(d+q('3.04')+rad)*sig)
    pp=S.Poly(S.expand(S.cancel(-mult*D**3*(d+16)**2*FF).subs(d,r+shift)),r)
    assert [pp.nth(i) for i in range(len(expected))]==expected
    if label=='bounded':assert 18908-87*200>0
    print('R273',label,'polynomial identity exact')
# T134 lower clock from rigorous moment intervals printed in that lemma.
F0lo,F0hi=map(q,['.72416481','.72416483']);F1lo,F1hi=map(q,['.51533178','.51533180'])
cl=q('.76');c1=q('1.14')
Glo=(1-c1*F1hi)/2;Ghi=(1-c1*F1lo)/2
Hhi=(F1hi-c1*Glo)/2
Tlo=F0lo-F1hi-cl*Ghi
lower=2/cl-cl*Hhi/Tlo
assert Tlo>0 and lower>q('.586')
assert S.Rational(9,16)*S.Rational(48,19)<q('1.2')**2
print('T134 clock lower from directed F intervals',float(lower))
Path(__file__).with_name('independent-inverse.json').write_text(json.dumps(results,indent=2)+'\n')
print('All inverse-interface scalar checks passed.')
# R296 uses a positive next-odd-mode gap, but not R273's b<=.254 specialization.
# S98zzv Part 1, in its five needed tangent dimensions, has no spare-line premise.
for dd in range(20,25):
    sigma=q('.10');CC=q('.38')**2+4*(1+sigma);kk=dd+CC/2
    FF=sigma*kk/(1-sigma)+(1-sigma)*CC*(dd+CC/4)/(4*(kk-16*(1-sigma)))
    assert kk>16*(1-sigma) and FF<8
    print('S98zzv needed d',dd,'F',float(FF))
# Reconstruct the two T134 Gaussian moment enclosures without taking them as input.
def arctan_inv(a,n):return sum((F((-1)**j,(2*j+1)*a**(2*j+1)) for j in range(n)),F(0))
pi_lo=16*arctan_inv(5,26)-4*arctan_inv(239,27)
pi_hi=16*arctan_inv(5,27)-4*arctan_inv(239,26)
rootlo=F('.8862269254527579');roothi=F('.8862269254527581')
assert 4*rootlo**2<pi_lo<pi_hi<4*roothi**2
for cc,lo,hi in [(F('.38'),F('.72416481'),F('.72416483')),(F('1.14'),F('.51533178'),F('.51533180'))]:
    xx=cc/2;ww=xx*xx
    exlo=sum((ww**j/factorial(j) for j in range(13)),F(0))
    exhi=exlo+ww**13/F(factorial(13))/(1-ww/14)
    ilow=sum(((-1)**j*xx**(2*j+1)/F(factorial(j)*(2*j+1)) for j in range(12)),F(0))
    ihigh=ilow+xx**25/F(factorial(12)*25)
    flo=exlo*(rootlo-ihigh);fhi=exhi*(roothi-ilow)
    assert lo<flo<fhi<hi
    print('T134 F exact enclosure',float(cc),float(flo),float(fhi))
