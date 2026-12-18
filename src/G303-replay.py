# Python 3 with sympy. Exact rational check of G303 univariate polynomial summaries.
import sympy as s
import re
from math import comb
def exact(body):
    exec(re.sub(r'(?<!\w)(\d*\.\d+)',r'Q("\1")',body),globals())
Q=s.Rational
z=s.Symbol('z')
def bern(f,n):
    P=s.Poly(f,z)
    assert P.degree()<=n
    return [sum(P.nth(i)*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]

exact("""
g=.4968
for A,B in ((.027,1.17),(.0755,.615)):
    r=.16*.447*z
    H=A+B*r
    coeff=bern((H+.05148)*H**2-.1635*r*r/.447,3)
    print("cube",float(min(coeff)))
    assert min(coeff)>.000019
    r=.16*.447+z
    H=A+B*r
    assert min(s.Poly((H+.05148)*H**2-.1635*r*.16,z).all_coeffs())>0

x=g+(.65-g)*z
Y=.84
F=2.64*Y-4*x**2-.6496*x-.0225*((2.09+8.026*Y)*x**2-6*x**3)
co=bern(F**2-(6.49-46*(x-g))*(Y-x)**2,6)
print("weak quartic",*[float(j) for j in co])
assert all(x>y for x,y in zip(co,[.0014,.0425,.0479,.0329,.0129,.0042,.0235]))

u=.4*z
D=u*u
for r,alpha,a0,a1,a2,m in [
  (.447*D,0,1.86,-6.66,14.8,9.1),
  (.447*D,.093,7.75,-6.67,12.18,9.2),
  (.093,0,11.62,-9.38,.26,1.30),
  (.093,.093,15.12,-9.49,-.90,1.31)]:
    out=[]
    for k in (0,1):
      for lam in (.13,.279):
        gamma0=g+r-.033822*k+alpha
        h=.027+1.17*r
        p0=.15+h
        H=.076+.62*r
        G0=H+.304*D
        Hm=.504+.28*D
        Rm=r-.447*D
        n0=1.006*p0**2+.0225*D
        I=.005554+.15*(p0+.075)*r
        Ns=I+.15*p0*alpha+.0225*G0**2
        ns=.0405+Ns/.162
        Zs=1.864+1.39*lam+1.43*u
        Zc=Zs-2*(.992*k+gamma0-lam)
        As=(1.023+1.26*n0)*Rm+.0017*n0
        Ms=(.254*alpha+.0225*(.056+.28*D)*(gamma0-lam)+.000084+.00045*D
            +.075*(.15*Zc+As/.60+2.10*n0*(1.065*r+.015*u)+.134*(.497+1.52*r)*u))
        Rs=.0225*Hm*(gamma0-lam)
        Ss=(.25-g/2+.2484*.0225*k-r/2+Ns
            +.40*(.011322*k-alpha/2+2*Rs)+.60*(Ms+Rs)
            -.545*.0225*lam+lam*G0**2/1.68+.374*G0*(.232*u+.15*ns))
        W0=(2*(p0+.002)*(ns+.16*(p0+.011)*u)
            +(h+.308*D+.15*Hm)*.15*(1+k+.555-lam)/2)
        W1=.113*(G0+.084*D)
        den=(1.9775-D)**2
        j=.32
        TT=32*10.14*1.004*((.565*1.026*Ss+j**2/32+(2+j)**2*.0225*lam/64
              -j/8*(gamma0-.5-2*Ss))*den+(.125+1/(16*.065))*(W0+W1)**2)
        L=(6.49*(1-.0225*k)-46*r+12*D)/1.006-8.5*D-.90*1.09*.0225*k
        P=s.Poly(den*L-TT,z)
        assert P.degree()<=12
        low=[P.nth(i) for i in range(3)]
        tail=sum(max(0,-P.nth(i)) for i in range(3,13))
        assert all(x>y for x,y in zip(low,[a0,a1,a2])) and tail<m
        out.append(low+[-tail])
    print('power',*[float(min(a)) for a in zip(*out)])
""")