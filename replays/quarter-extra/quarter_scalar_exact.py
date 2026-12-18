"""Independent rational continuous certificates for entry pencils and projection constants."""
import sympy as S
from math import comb
R=S.Rational;z=S.symbols('z')
def q(x):return R(str(x))
def controls(p,a,b):
 p=S.Poly(S.expand(p.subs(z,a+(b-a)*z)),z);n=p.degree()
 if n<0:return [R(0)]
 return [sum(p.nth(i)*R(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
def certpoly(p,a,b,depth=0):
 cs=controls(p,a,b)
 if min(cs)>0:return min(cs)
 if depth==18:raise AssertionError(('uncertified polynomial',a,b,min(cs)))
 m=(a+b)/2;return min(certpoly(p,a,m,depth+1),certpoly(p,m,b,depth+1))
def pos(name,p,a=R(0),b=R(1)):
 num,den=S.fraction(S.cancel(p))
 if den.subs(z,(a+b)/2)<0:num,den=-num,-den
 certpoly(den,a,b);mn=certpoly(num,a,b);print(name,float(mn),flush=True)
# S28's all-eigenvalue barrier.
w=z;B=R(1,4);b2=B*B;h=1-b2;K=(1+q('1.157')*w)/(1-b2*b2);ell=1/((1-b2*b2)*(1-B*w));J=R(128,81)+ell*R(14,45);A=q('.94')+q('.45')*(w-q('1.70'))
pos('S28 barrier',(A-q('.62'))*(2-b2*K/(q('.62')*h)-q('.40'))-b2*K*J,q('1.70'),q('3.2'))
pos('S28 top-eigenvalue contradiction',(w-B)**2*(1-B*w)-A*(2-2*B*w+b2*(1+K)/2),q('1.70'),q('3.2'))
# R271 and R272 continuous operator and compensated-polar pencils.
for label in ['271','272']:
 T=q('1.016')
 if label=='271':
  g=q('.486');k=q('.66')+q('.34')*z;G=q('.70')+q('.30')*z;e=k/16;coef=q('1.514');mu=q('.33');ylo=q('.65')
  ds=q('.374')+q('.13')*z;om=q('.262')+q('.246')*z;h=q('.235')+q('.182')*z;K=q('1.136')+q('.187')*z
  m=q('.308')+q('.281')*z;n=q('.249')+q('.16')*z;L1=q('.074')+q('.098')*z;L2=q('.023')+q('.014')*z;alpha=q('.156')
  beta=q('2.082');u=q('.90');s=q('.042')+q('.052')*z;pm=q('.0525')+q('.054')*z;Lminus=q('.44')*q('.22')
 else:
  g=q('.490');k=q('.46');G=q('.61')+q('.09')*z;e=k/16;coef=q('1.510');mu=q('.57');ylo=q('.76')
  ds=q('.240')+q('.075')*z;om=q('.156')+q('.076')*z;h=q('.153')+q('.060')*z;K=q('1.070')+q('.045')*z
  m=q('.183')+q('.074')*z;n=q('.195')+q('.045')*z;L1=q('.0305')+q('.011')*z;L2=q('.011')+q('.0025')*z;alpha=q('.077')
  beta=q('2.071');u=q('.96');s=q('.022')+q('.015')*z;pm=q('.033')+q('.013')*z;Lminus=q('.47')*q('.22')
 rho=B+h;r0=G-g+coef*e
 pos(label+' size',ds*((g-e)**2+(g+mu*G)*r0)-(1-g)*r0)
 pos(label+' translation',2*(g-e)*om+(g+mu*G)*om**2-r0)
 pos(label+' K',K*(1-e*ds)-1-rho*h)
 for y in [ylo,R(1)]:pos(label+' top summand '+str(y),(h+B*(y-g))*(h-B*y*om)**2-B*K*(1-g)*om**2)
 pos(label+' L1',2*g*B*L1-K*e*ds);pos(label+' L2',2*(h+ylo*B)*L2-K*e*ds)
 for idx,v in enumerate([B*B*(1-g)**2+L1**2/alpha,(1+1/alpha)*L1**2,(h+L2)**2+L2**2/alpha]):pos(label+' midpoint '+str(idx),m*m-T*K*(1+alpha)*v)
 V=g*g*B*B+B*(rho+g*B)*r0+e*m*m
 pos(label+' normal trace',n*n-V)
 pos(label+' scalar pressure vertex',pm-(B+2*s)**2/4-2*s*B)
 pos(label+' scalar pressure end',pm-h*(B+h)+2*s*(h+2*B))
 Lplus=rho+T*K*rho*e*ds/4;p0=u*u*B*ds*(m*m/(8*s)-Lminus/2)
 pos(label+' positive p0',p0)
 if label=='271':
  AA=q('.99')*V+q('.0694')*G+u*u*B*s*(k+G)
  PP=p0*(beta*G-2*V)
  CC=u*u*(n*((1+T*K)*pm/2+K*e*ds)+s*(Lplus+B)*e*(1+ds*(K+beta*beta*k*ds)))
  A0=q('.1202')+q('.1422')*z;P0=q('.0237')+q('.0529')*z;C0=q('.0169')+q('.0505')*z
  pos(label+' A envelope',A0-AA);pos(label+' P envelope',P0-PP);pos(label+' C envelope',C0-CC)
  gm=g-coef*e;Vlow=g*g*B*B+e*m*m;Alow=q('.99')*Vlow+q('.0694')*gm+u*u*B*s*(k+gm)
  pos(label+' kappa face',q('.19')*k+q('.016')-(q('.25')-q('.4')*gm+Alow+C0*C0/(8*(q('.0811')-q('.035')))))
  pos(label+' gamma face',G-(q('.593')+q('.121')*z+A0+(P0-q('.0751'))*G/2+C0*(q('.420')+q('.086')*z)+q('.0005')-(q('.026')+q('.022')*z)*(q('.21')+q('.07')*z)))
 else:
  AA=q('.9984')*V+q('.06496')*G+u*u*B*s*(k+G);PP=p0*(beta*G-2*V)
  CC=u*u*(n*((1+T*K)*pm/2+K*e*ds)+s*(Lplus+B)*e*(q('.62')+ds*(K+beta*beta*k*ds)/q('.62')))
  pos(label+' A envelope',q('.0825')+q('.0268')*z-AA)
  pos(label+' P envelope',q('.0092')+q('.0076')*z-PP)
  pos(label+' C envelope',q('.0081')+q('.0063')*z-CC)
  pos(label+' gamma contradiction',G-(q('.55228')+q('.0408')*z+q('.05489')+q('.02745')*z+q('.00058')*z*z+q('.001')))
# V281 integrated three line prices, retaining the common dispersion.
D=z;g=q('.490');q0=q('6.70')-q('8.75')*D-q('27.04')*D*D
for kap,a0,a1 in [('.50','6.46','3.58'),('.32','6.54','4.09'),('.285','6.55','4.18')]:
 e=q(kap)/16;ell=(g-e)**2/(1-g)
 num=q0*(1-e)+(q('29.86')+30*D)*ell*D/(1-q('1.45')*D)-q('1.016')*q('.30')*q('1.326')*q('1.22')*e
 pos('V281 '+kap,num-(q('1.002')+q('.039')*D)*(q(a0)+q(a1)*D),R(0),q('.24'))
# V282 denominator corrections: both are maximal at x=g,J=.155.
x=z;Tc=q('11.65')-q('49.19')*x-q('3.76')*x*x+q('2.526')*x**3;Zc=6*x*x+q('.28125')*x**3
C0=q('.6')*Tc+q('2.8')*Zc+q('.646')*q('.155');C1=q('1.2')*Tc-q('2.4')*Zc+q('9.052')*q('.155')
pos('V282 denominator constant',q('.826')-1-q('.0484')*C0,q('.49'),q('.675'))
pos('V282 denominator inverse-m',q('17.14')-18-q('.0484')*C1,q('.49'),q('.675'))
assert q('.264')*(q('4.417')+q('3.66')*q('.264')*q('.51'))<q('2.174')-q('.875')
print('ALL CONTINUOUS ENTRY/PROJECTION CERTIFICATES PASSED')
