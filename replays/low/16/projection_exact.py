"""Exact rational tests of spectral floors and low-mode fractions.
All aperture inputs remain conditional on their separate audit.
"""
from fractions import Fraction as Q
def q(x): return Q(str(x))
bp=q('.25342');bm=q('.25083')
def sq_lt(a,b): assert a*a<b
def basic(n,sg,be,proj,s0,gap):
    sg=q(sg);be=q(be);proj=q(proj);s0=q(s0)
    out=1+sg-(1+sg-be)*proj*proj/s0
    assert out>q(gap)
    print('n',n,'coordinate-orthogonal lower bound',float(out))
basic(17,.5,.876,.092,.898,1.494)
basic(18,Q(16,29),.81,.120,.852,1.538)
basic(19,Q(16,30),.81,.148,.855,1.51)
basic(20,.54,.81,.167,.841,1.51)
# Position projection norm bounds used by those rows, no roots necessary.
for ab,S,sg,proj in [(q('.0635'),q('.656'),q('.5'),q('.092')),(q('.0635'),q('1.35'),Q(16,29),q('.120')),(q('.06152'),q('2.02744'),Q(16,30),q('.148')),(q('.061'),q('2.694'),q('.54'),q('.167'))]:
    assert ab*ab*S/(sg+ab)**2<proj*proj
assert bp*bp*q('.208')<(1-q('.876'))**2*(q('.898')-q('.092')**2)

# R281 n21 and R282 n22: bootstrap spectral floor via the residual.
for n,N,s0,F,R,sg,beta,gap in [(21,'.233','.847','.45330','.0103','.54','.865','1.535'),(22,'.247','.837','.464','.0122','.546','.861','1.540')]:
    N,s0,F,R,sg,beta=map(q,[N,s0,F,R,sg,beta])
    first=R+(1-q('.81'))**2*F/(4*bm)
    projection=bp*bp*first/(sg*sg*(1+sg-q('.81')))
    assert bp*bp*N<(1-beta)**2*(s0-projection)
    usebeta=beta if n==21 else q('.86')
    price=R+(1-usebeta)**2*F/(4*bm)
    loss=bp*bp*price/(s0*sg*sg)
    assert 1+sg-loss>q(gap)
    print('n',n,'projection',float(projection),'loss',float(loss),'gap',float(1+sg-loss))

# n22 moving-split consumer uses its own sharper Gamma<.0118 (not .0122).
price=q('.0118')+q('.14')**2*q('.465')/(4*bm)
q0=bp*bp*price/(q('.837')*q('.546')**2*(q('1.546')-q('.86')))
assert q0<q('.00784')
print('n22 S98zzzg low fraction',float(q0))

# R283/R288 direct rows, with the exact conservative inputs printed there.
rows=[(22,'.247','.837','.464','.0122','.59','.858','.00475'),
      (23,'.260','.829','.473','.0142','.58','.853','.00562'),
      (24,'.271','.822','.481','.0162','.57','.849','.00653'),
      (25,'.281','.815','.487','.0182','.56','.845','.00751'),
      (26,'.264','.826','.476','.01388','.55','.851','.00628'),
      (27,'.273','.820','.482','.01477','.54','.848','.00695')]
for n,N,s0,F,R,sg,beta,cap in rows:
    N,s0,F,R,sg,beta,cap=map(q,[N,s0,F,R,sg,beta,cap])
    projection=bp*bp*N/(sg*sg)
    assert bp*bp*N<(1-beta)**2*(s0-projection)
    # Keep b paired in b²R+b(1-beta)²F/4; it increases with b.
    loss=(bp*bp*R+bp*(1-beta)**2*F/4)/(s0*sg*sg)
    assert loss<cap
    print('n',n,'low projection loss',float(loss),'relative fraction',float(loss/(1+sg-beta)))
print('All floor/projection assertions: PASS')
