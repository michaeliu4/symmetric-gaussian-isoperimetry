"""Exact local sign checks for the rows of G312 and S33. No numerical inputs."""
import sympy as s
from sympy import Rational as q
import re
def exact(script):
    exec(re.sub(r'(?<!\w)(\d*\.\d+)',r'q("\1")',script),globals())
exact("""
z,R,l,k,y,g=s.symbols('z R l k y g')
D=z*z
def positive_coeffs(expr):
    assert min(s.Poly(expr,z,R,l,k).coeffs())>=0,expr
J=.93625*g-.01501-.165*R-.0025*k+.088*l-.017*D-.018*z
J0=.4437+.771*R-.091*k+.088*l-.017*D-.018*z
positive_coeffs(J.subs(g,.49+R-.094375*k)-J0)
lmax=.274+.27*R+.015*D+.016*z
kmax=.693+.022*R-1.627*l+.072*D+.076*z
el=g+.46**2*1.008-.92*J-l
ek=1.25+3.882*g-5*J-1.50*l-1.28*k-.108
assert el.diff(g)>0 and ek.diff(g)<0
positive_coeffs(-el.subs(g,.49+R-1.51*.0484*k).subs(l,lmax))
positive_coeffs(-ek.subs(g,.49+R-.094375*k).subs(k,kmax))
def derived(JJ,kk):
    T=y*(1-2*JJ-.99*(.36-.16*y))+(1.02*(1+D)-.0484*y)*l+.8*(.0345+.075*k)
    assert T.diff(k).subs(y,.78)>0
    T=T.subs(k,kk)
    assert T.diff(l).subs({y:1,z:0})>.39
    T=s.expand(T.subs(l,lmax))
    assert T.diff(y,2)>0
    return T
T=derived(J0,kmax)
for Y,A,B,C,E,F in [(.78,.21526,.05170,.32829,1.05889,.097),(1,.22002,.06083,.33694,1.42817,.240)]:
    P=A+B*z+C*D+.01632*z**3+.0153*D**2-(E-.2754*D)*R
    positive_coeffs(P-T.subs(y,Y))
    assert E>.2754*.24
    assert C+.01632*.49-.41*E<=-F
    assert .0153-.41*1.45*E+.41*.2754*(1+1.45*.24)<0
    assert A+B*B/(4*F)<.225
print('G312 signs pass')
T=derived(.4437+.795*R-.089*k+.090*l-.018*z-.003*D,.4831-1.077*l+.05*z+.024*D+.067*R)
for Y in (.85,1):
    for RR in (0,.1):
        diff=.218+.41*D-1.20*R-T
        positive_coeffs(diff.subs({y:Y,R:RR})-(.01415-.05647*z+.08323*D-.01632*z**3-.0153*D**2))
assert .08323-.01632*.347-.0153*.12>.075 and .014-.057**2/(4*.075)>0
print('S33 signs pass')
""")

# Exact integration of the two logarithmic minorants in the derivative lemma.
z,r,v,b=s.symbols('z r v b')
A=-b*z+v*z**3/3-v**2*z**4/4+b*v*(z**2/2-v*z**3/3)
B=-v*r+v**2*r**2/2-v**3*r**3/3
def integral(p):
    pz=s.Poly(s.integrate(p,(r,0,z)),z)
    return s.expand(sum(c*s.gamma(q(j+1,2))/2 for (j,),c in pz.terms()))
T=integral((r+b)*r*(q('1.5')+A+2*B))
sp=s.sqrt(s.pi)
assert s.expand(T.subs(v,b)-(q(1,4)-sp*b/48-q('.3')*b*b-53*sp*b**3/384-q('.3')*b**4))==0
N=integral(r*(q('1.3')+A+B+b*v**3*z**4/4))
assert s.expand(N-(15*sp*b*v**3/128-v**3/15-b*v**2/6-9*sp*v**2/128+3*sp*b*v/32-b/4+13*sp/80))==0
print('T270 derivative integral polynomials pass')
