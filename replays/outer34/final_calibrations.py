"""Only contact-calibration constants not already asserted by earlier scalar jobs."""
from pathlib import Path
from fractions import Fraction as F
from math import prod,factorial
p=Path(__file__).resolve().parent
s=(p/'independent_apertures.py').read_text();exec(s[:s.index('floors3=')].replace('T=10**42','T=10**25'))
for mass,cap,bfloor in [('.6176348','.5286162','.60627'),('.628','.522163786','.63875'),('.630','.52088010','.64503'),('.638','.51561910','.6702')]:
 pos(I(cap)-j(3,mass));pos(pressure(3,mass)-I(bfloor));print('chi3 calibration PASS',mass,cap,bfloor,flush=True)
for bs,cap in [('.638','.284827877'),('.697','.263418825')]:
 b=I(bs);r=(b+(b*b+8).sqrt())/2;rho,m=at(3,r);W=rho-b*(1-m);pos(I(cap)-W)
 # W''=rho/(1+2/r²)>.28 throughout via decreasing rho, increasing radius.
 print('W3 pressure envelope PASS',bs,W.view(),flush=True)
rlo=(I('.638')+(I('.638')**2+8).sqrt())/2;rhi=(I('.697')+(I('.697')**2+8).sqrt())/2
pos(at(3,rhi)[0]/(1+2/(rlo*rlo))-I('.28'))
# Scalar concavity windows used by V060/62/63/64 and V066/S097.
for k,low,high in [(3,'.6176348','.646214'),(4,'.60058488','.617635')]:
 rlo=quant(k,low);rhi=quant(k,high);plo=j(k,high);phi=j(k,low)
 pos((1+(k-1)/(rhi*rhi))/phi-I(3))
 if k==4:pos(I('3.30')-(1+(k-1)/(rlo*rlo))/plo)
 print('profile second derivative window PASS',k,flush=True)
pos(I('.53797555')-j(4,'.60058488'));pos(pressure(4,'.60058488')-I('.52131'));pos(I('.52132')-pressure(4,'.60058488'))
print('S097 base tangent constants PASS',flush=True)
# V060 knot constants use its exact rational anchor bracket, conservatively.
Rlo=F('2.044179603970080832725097017465');Rhi=Rlo+F(1,10**30);RR=I(Rlo)+I(0,I(F(1,10**30)).hi)
rho,mass=at(4,RR);c=16*rho/(RR**3);beta=RR-3/RR
pos(c-I('.99'));pos(I(1)-c);pos(I('.0106')-(I('.628')-mass)/c)
# beta+.41*(.638-beta)<b3(tau34), with conservative lower knot mass .6176348.
pos(pressure(3,'.6176348')-(beta+I('.41')*(I('.638')-beta)))
print('V060 normalized knot c/omega and strict slope gain PASS',flush=True)
RR=I('2.266449363199976077080786644676')+I(0,I('1e-30').hi);rho,mass=at(5,RR);c=50*rho/(RR**4)
pos(c-I('1.019'));pos(I('.017')-(I('.617635')-mass)/c)
print('V066 normalized knot c/omega PASS',flush=True)
# Characteristic-function errors and replacement sensitivities for V062/63/64.
rem=F(267,1000)*prod(range(1,20,2))*F(1,2)**20/factorial(20)+F(169,10**23)
assert rem<F('1e-16') and rem*F('9.7')**5<F('1e-11') and F(1,10**19)+F(1,2)*F(10)**4*rem<F('1e-12')
rem=F(prod(range(1,24,2)),48)*F(1,2)**24/factorial(24)+F(458,10**28)
assert rem<F('1e-21') and rem*12**9<F('1e-11') and F(1,10**20)+F(1,2)*12**8*rem<F('1e-12')
print('V062/V063/V064 replacement Taylor reserves PASS',flush=True)
