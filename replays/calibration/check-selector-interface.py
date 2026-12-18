"""Exact checks of R194 -> R194a's initial domain and algebraic gates.

This does not repeat the already completed 88,258-node sign replay.
It verifies the inequalities which authorize that replay's domain.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import hashlib, json

HERE=Path(__file__).resolve().parent
BASE=HERE.parent.parent
q=F
checks=[]
def pos(name,value):
    assert value>0,(name,value)
    checks.append((name,str(value),float(value)))
def rootup(v):
    scale=10**40
    a=isqrt(v.numerator*scale**2//v.denominator)
    return q(a+1,scale)

bp,bm,lp,lm,m,G,N=map(q,['.2535','.2508','.0643','.0629','.477','.445','.356'])
ym=q('.98614')
pos('b lower',q('.25083')-bm)
pos('b upper',bp-q('.25342'))
pos('lambda lower',q('.25083')**2-lm)
pos('lambda upper',lp-q('.25342')**2)
eta=(1-lp*ym)**2*(1+q('.465')*lm)**2
pos('eta > .929',eta-q('.929'))
pos('rminus first branch',q('.386')-q('.373'))
pos('rminus second branch',(q('.3993')-q('.373'))*q('.39')-q('.0101'))
factor=1+q('.373')*q('.929')
flow=factor*q('.39')
fup=1/(1-q('.73')*bp)
pos('f > .50',flow-q('.50'))
pos('f < 1.228',q('1.228')-fup)
pos('f < 1.229',q('1.229')-fup)
pos('p > .317',q('.39')/q('1.228')-q('.317'))
pos('p < .745',q('.745')-1/factor)
pos('X > .003',q('.006325')*flow-q('.003'))
Tup=q('.88')*(q('.318')+lp)
pos('T strengthened upper < .353',q('.353')-Tup)
pos('X < .414',q('.414')-Tup*q('1.228'))
pos('xi < .92',q('.92')-q('1.228')*(1-m*q('.25083')/G))
pos('rminus > .36 ell',q('.373')-q('.36'))

# Signs needed before dividing and before substituting lower q0.
qlow=1-lp*ym
Qlow=qlow-lp*q('.745')*q('.414')
pos('q0 lower positive',qlow)
pos('Q lower positive',Qlow)
zu=47*lp/16+q('1.75')*lp
uu=q('.414')*zu*(1-q('.317'))/eta
pos('W denominator',(1-N)*(1-uu/m)-m*lp)
pos('omega0 denominator on feasible boxes',m*bm/G-m*lm-q('.04'))
pos('hminus-1 < .0324',q('.0324')-q('.486')*lp/(1-q('.486')*lp))
secant=(1-q('.486')*lp)*(1-q('.73')*bp)/(q('.486')*q('.73')*bp)
pos('secant price > 8.7',secant-q('8.7'))
Vmin=1/q('.88')-lp*q('.87')
pos('first-test zeta denominator',Vmin-q('.2401')*q('.87')*q('2.033'))
vvmin=Vmin/q('1.229')
pos('positive first sU bracket',vvmin-bp*ym*lp*(1+q('.36')*q('.745'))/G)
pos('positive resolvent numerator',1/q('1.229')-(1-q('.486')*lp)*(1-q('.73')*bp))
pos('monotonic trace y(1-lambda y)',1-2*lp*ym)
pos('O debit coefficient epsilon=0',q('1.407')-ym)
pos('O debit coefficient epsilon=1',q('.259')-bp*ym)
aj=2*q('1.13')/q('1.6825')
quad=aj*q('1.915')-(1+1/q('.13'))*q('.38')**2/q('.935')
pos('J0 quadratic concave',quad)
# Uniform Es floor used in converting 1-Es to the rational H ceiling.
ell=q('.87'); T=q('.353')
# Use a rigorous upper inverse square root (not reciprocal of upper root).
var=T*(rootup(ell)+rootup(1/q('.935')))**2/2
pos('Es > .92',1-lp*ym-lp*ell*T-lp*var-q('.92')**2)
pos('sqrt 1.98 < 1.408',q('1.408')**2-q('1.98'))

src=BASE/'src'/'R194a.cpp'
replayed=BASE/'replays'/'tie16'/'R194a.cpp'
assert src.read_bytes()==replayed.read_bytes()
code=src.read_text()
assert 'array<I,7>{.317_q,.38_q,.5_q,.62_q,.70_q,.73_q,.745_q}' in code
assert 'for(int j=5;j>=0;j--)' in code
assert 'node({.003_q,p[j],.5_q,.5_q,0._q,0._q},{.414_q,p[j+1],1.229_q,.98614_q,.92_q,1._q},1)' in code
rows=[[int(a) for a in line.split()] for line in (BASE/'replays/tie16/R194a.replay.out').read_text().splitlines() if line.strip()]
assert [r[0] for r in rows]==[4,3,2,1,0,-1]
for index,visits,depth,discard,first,second,margin in rows:
    assert visits==2*(discard+first+second)-1
    assert margin>10000 and depth<=50
assert sum(r[1] for r in rows)==88258
assert sum(r[3]+r[4]+r[5] for r in rows)==44132
report={'status':'PASS','strict_rational_checks':len(checks),'checks':checks,
        'f_lower':str(flow),'p_upper':str(1/factor),'X_lower':str(q('.006325')*flow),
        'X_upper':str(Tup*q('1.228')),'completed_replay_rows':rows,
        'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest()}
(HERE/'selector-interface.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS',len(checks),'rational interface gates; exact source identity; six strips and 44132 leaves')
