"""Exact checks on entire continuous R256/R257 entry ray, not endpoint sampling."""
import sympy as s
from math import comb
z=s.Symbol('z');q=s.Rational

def bern(p):
 p=s.Poly(s.cancel(p),z,domain=s.QQ);n=p.degree()
 return [sum(p.nth(j)*q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def split(a):
 l=[a[0]];r=[a[-1]]
 while len(a)>1:a=[(b+c)/2 for b,c in zip(a,a[1:])];l.append(a[0]);r.append(a[-1])
 return l,r[::-1]
def cert(a,d=0):
 if min(a)>0:return min(a),d
 assert d<20
 l,r=split(a);ll,ld=cert(l,d+1);rr,rd=cert(r,d+1);return min(ll,rr),max(ld,rd)
def pos(name,expr):
 num,den=s.fraction(s.cancel(expr));dl,dd=cert(bern(den));lo,depth=cert(bern(num));print(name,'numerator margin',float(lo),'depth',depth)
B=q('.18');g=q('.494');d=q('.264')+q('.106')*z;kap=q('1.27')+q('.45')*z;t=q('.617')+q('.070')*z;gamma=q('.604')+q('.103')*z+q('.038')*z*z;lam=q('.31')+q('.145')*z
e=B*B*kap;r=gamma-g+(2-g)*e;R=g+q('.46')*gamma
om=q('.168')+q('.135')*z;P=q('.15')+q('.083')*z;K=q('1.123')+q('.077')*z;rho=P+B
pos('R257 size',d*((g-e)**2+R*r)-(1-g)*r)
pos('R257 translated',2*om*(g-e)+R*om*om-r)
pos('R257 K',K*(1-e*d)-1-rho*rho)
for y in [q('.7'),q(1)]:pos('R257 top '+str(y),(P+B*(y-g))*(P-B*y*om)**2-(1-g)*K*B*om*om)
L1=q('.0687')+q('.0705')*z;L2=q('.0222')+q('.0124')*z
pos('R257 L1',2*g*B*L1-K*e*d);pos('R257 L2',2*(P+q('.70')*B)*L2-K*e*d)
A1=q('.218')+q('.138')*z;H1=q('.108')+q('.016')*z
pref=(q('1.228')+q('.043')*z)**2
pos('R257 similarity',pref-q('1.009')*K*q('1.33'))
for name,norm in [('low1',q('.0911')**2+L1*L1/q('.33')),('low2',L1*L1*(1+1/q('.33'))),('high',(P+L2)**2+L2*L2/q('.33'))]:pos('R257 norm '+name,A1*A1-pref*norm)
pos('R257 lower symmetric',H1-((1-g)*B+q('1.009')*K*rho*B*B*kap*d/4+B*kap*d/(8*q('.49'))))
i=g*g*B*B+B*(rho+g*B)*r;N1=i+e*A1*A1
pos('R257 normal norm',(q('.1512')+q('.062')*z)**2-N1)
pos('R257 fourth spectral',(q('.0593')+q('.036')*z)**2-K*d*(B*B*(1-g)**2+B*r*(P-B*(q('.70')-g))))
H4=q('1.009')*K*(q('.0593')+q('.036')*z+K*e*d*(q('2.20')+q('1.25')*z))
u=q('.92');W0=N1+(q('.36')*u*H1+(1-u)**2)*gamma;B0=u*u*A1*A1/q('1.40')-q('.36')*u*H1-q('.01134');ell=q('.019')+q('.031')*z
# Rational upper bounds on all square roots in the pressure cost.
pos('R257 L pressure',ell-B*u*u*(H4*(q('1.008')+q('.080')*z)+A1*A1*(q('.917')+q('.154')*z)+A1*(q('.1512')+q('.062')*z))/q('1.414213562373095'))
pos('R257 gamma face',gamma-(q('.54955')+q('.455')*(gamma-q('.604'))+W0+ell*(q('.55')+q('.065')*z)+B0*gamma/2+q('.0006')))
pos('R257 lambda face',lam-(q('.2511')+W0+ell*(q('.557')+q('.131')*z)+B0*lam))
pos('R257 angular face',t*t-gamma/2*(1+q('.146')*(q('.786')+q('.045')*z)+q('.00267')*t)**2)
# R256 normal face, with exactly the printed upper coefficients.
A0=q('1.015')+q('.16')*z;qq=q('.584')+q('.18')*z;HH=q('.753')+q('.11')*z;j=q('.84')+q('.28')*z
Z0=1+q('.0324')*d*(2*HH+j);Z1=q('.209')+q('.067')*z+q('.0324')*d*(q('.54')*HH+j)
UE=A0+lam*Z0/2+q('.886')*Z1+lam*A0/q('1.772')+B*(qq+B*lam)*(q('.792')-q('.062')*z)-q('.0827')*qq-t+q('.015')*lam+q('1.00405')/4
pos('R256 normal face',kap*(1-q('2.13')*q('.0324')*d*kap)-UE)
print('All reconstructed R256/R257 continuous-ray inequalities passed exact arithmetic.')
