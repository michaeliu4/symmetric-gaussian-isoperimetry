"""Ancillary scalar checks for the revised 16/17 section.
Run python3 bridge.py in this directory. This checks exact roundings,
file references and selected output summaries. The full finite tests
and their associated mathematical reductions are separate inputs.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import re, ast

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")
root=Path(__file__).resolve().parents[3]
refs=set(re.findall(r"\\nolinkurl\{([^}]+)\}",Path(__file__).with_name("large.tex").read_text()))
for ref in sorted(refs):
    assert any((base/ref).exists() for base in (root, root/'src',root/'replays/earlyhigh/far')), ref
print("Manuscript file references found",len(refs))

def q(x):
    return F(str(x))
def hi(x):
    assert x>=0
    return F(isqrt(x.numerator*10**32//x.denominator)+1,10**16)
def lo(x):
    return hi(x)-F(1,10**16)
b,p=q(.254),q(.25342)
assert (q(.477)*q(.25))**2>q(.014)
for s in [q(.014),F(1)]:
    assert (1-q(.074)*s)/q(2.074)>q(.486)*(1-s)
assert 27*q(.22039)**2>q(1.302) and 47*q(.14)**2+p*q(.14)<1
assert q(.115)*11*q(.935)/27>q(.006325)
assert q(.73)/((1-q(.73)*b)*q(.477)*q(.25))<9
assert q(.52956)-q(.01160)-q(.13024)>q(.386)
assert q(1.059)+q(.0646)*q(.90)<1/q(.88)
tmax=q(.88)*(q(.302)+q(.0643))
assert tmax<q(.323) and q(.87)*tmax<q(.281)
assert q(.7656)*(q(.298)+q(.87)*p*p)<q(.271)
assert q(.201)/p>q(.79) and q(.21820)/q(.25083)<q(.87)
print("Moment bounds and mean window pass")

u=hi(F(1,15))
assert q(.25820)>u and q(.575)**3+q(.125)*lo(1-q(.575)**2)**3>u
assert 1-p*q(1.32)*u>q(.913) and 1-p*q(1.14)*q(.38)>q(.89)
assert q(.25341739)*u<q(.065433) and q(.25083684)/4>q(.062709)
assert q(.14)*q(.031)*q(.014)/(q(.031)+q(.014))<q(.001351)
assert (q(.81)+q(.001351))**10*q(1.14)**7<q(.89)**10
assert (q(.330232)-q(.08))*(u-q(.25))<q(.002052)
rows=(root/"replays/calibration/V176.out").read_text().splitlines()[1:]
lift=[ast.literal_eval(row.split(" ",1)[1]) for row in rows]
assert len(lift)==10 and [max(col) for col in zip(*lift)]==[4084,14606,28211,8821,9285,-190105,3278,-209477]
print("Lift, decrement and V176 output checks pass")

omega=b/q(4.48)
d=1-b*b/2
c=q(.16)*q(.39)+(q(2.24)*b*b/(2-q(1.25)*b)+omega+(omega+b*q(.40))**2/4)*q(.32)
theta=(2*b*b+2*omega+b*q(.40))/d
assert c<q(.11004) and theta<q(.356)
h=q(.077)
assert 2*h>q(.11004)/d+q(.356)*hi(h*q(.16))
assert b*b*q(1.98)<q(.372)**2*q(.926)
for L,m in [(q(.32),q(.946)),(q(.271),q(.948))]:
    assert q(.926)-b*b*(hi(h)+hi(L/2))**2>m*m
assert q(.281)+hi(q(.281)*q(.323)/q(.935))+q(.054)<q(.660)
for name,n,minimum in [("B189-mean",12,q(.0124458)),("B204-high2",16,q(.0078580))]:
    vals=[F(s.split()[-1]) for s in (root/("replays/tie16/"+name+".replay.out")).read_text().splitlines() if name=="B189-mean" or s.split()[3]=="511/1000"]
    assert len(vals)==n and min(vals)>minimum
    print(name,n,"reported minima exceed",minimum)
print("Mean and radial bounds pass")

for B in (q(.03125),q(.0646)):
    assert 2*(1-B)+84*(1-lo(1-B))**2<q(1.963)
assert q(8.4)*q(.0646)*q(1.318)/q(.967)<q(.740)
assert q(31.46)*q(.0646)<q(2.033)
assert q(10.60)*q(.0646)/q(.929)<q(.740)
assert (1-p*p*q(.98614))**2*(1+q(.465)*q(.25)**2)**2>q(.929)
assert q(.390)*(1+q(.373)*q(.929))>q(.525)
assert q(.88)*(q(.318)+q(.0643))*q(1.228)<q(.414)
assert q(1.228)*(1-q(.477)*q(.25083)/q(.445))<q(.92)
assert 3*q(.0082)*q(1.017)+F(4,3)*q(.0328)**2<q(.0266)
assert q(.0266)<q(2.65)*q(.006)*q(1.6825)
assert q(.254)*q(.032)**2<q(2.65)*q(.00012)*q(1.6825)
ell=q(.390)
assert 1/q(.477)+q(.74)*(q(1.228)-ell)<q(2.717) and hi(ell/q(.935))<q(.646)
def gap(r,g):
    J=q(1.116)*2/q(1.6825)*(q(1.915)*(1-r*r)-q(3.2)*g+q(.222)*(ell+q(.646)*r))+(1+1/q(.116))*q(.38)**2/q(.935)*r*r
    C=q(1.963)*q(2.717)+q(.740)*(ell+q(.646)*r)+q(2.033)*g
    return (1-q(.0646)*ell)**2-q(1.287)*(q(.929)*q(.2401)*ell*C+q(.071)*q(2.717)*g+q(.0646)*ell/q(.287)*J)
assert gap(0,0)>q(.0208) and (gap(1,0)-gap(-1,0))/2>-q(.0751)
assert (gap(1,0)+gap(-1,0))/2-gap(0,0)>q(.1191) and gap(0,1)-gap(0,0)>q(.0037)
assert 4*q(.1191)*q(.0208)>q(.0751)**2
data=[list(map(int,line.split())) for line in (root/"replays/tie16/R194a.replay.out").read_text().splitlines()]
assert [d[0] for d in data]==[4,3,2,1,0,-1]
assert all(v==2*(i+j+k)-1 for _,v,_,i,j,k,_ in data)
assert sum(sum(r[3:6]) for r in data)==44132 and min(r[-1] for r in data)==11155
assert [r[3:6] for r in data[::-1]]==[[5,5,29],[22,34,261],[167,199,2080],[1665,526,9780],[2046,464,10698],[2424,560,13167]]
print("Selector endpoints, low-ratio polynomial and six recorded rows pass")

for vals in [(.383278,.155,.235,.688,.689,.07859),(.38,.35,-.04375,.8419,.842,.08492)]:
    c,a,d,l,r,bound=map(q,vals)
    slope=lambda t: 2*c-3*a*t-4*d*t*t
    assert slope(l)>=0>=slope(r)
    assert r*r*(c-a*l-d*l*l)<bound
assert q(.89)**10>q(.432)**10*q(2.8)**7
t=q(1.84)
c=q(.002)*t**3+q(.0244)*t**2-q(.11)*t+q(.11)
de=q(.006)*t**2+q(.0488)*t-q(.11)
assert 4*c*(q(.006)*t+q(.0244)-q(.00168))>de*de
assert q(.9)+q(.085)/(1-q(.73)*b)<q(1.005)
assert q(.73)/(1-q(.73)*b)<q(.897)
assert q(.110)*q(.660)*b/q(.477)<q(.04)
assert q(.110)*q(.660)*b*b/q(.477)<q(.01)
assert q(.072)-b*b*q(.69)**2>0
print("Height envelopes and noncommuting clip bounds pass")

assert q(.966)**2+b*q(.25)*q(.966)<1
eq=q(.206)-(q(.409)-q(.001633)/q(.0292))**2/(4*q(.157))
assert eq*(q(.25)-hi(F(1,20)))**2>q(.0000052)
for vals in [(.509,.696,1.14,.141,.0737),(.509,.536,.771,.141,.0381),(.666,.536,.97,.22,.1339)]:
    H,t,P,E,m=map(q,vals)
    assert H-q(.12)*P-q(.167)/t-E*hi(q(.12)/t)>m
print("Twenty-equal-slot pure G229 lower margin and three R203 margins pass")
