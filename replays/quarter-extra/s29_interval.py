"""Directed exact-rational interval replay of S29 rows from independently assembled formulas."""
from interval_core import *
m=IMath()
q=I
B=q('.25');ss=q('1.016');xi=q('.80');s0=q('1.106')
rows=[
'.472 1.120 1.390 .074 .348 2.018 1.245 1.245 2.448 .154 .696',
'.478 1.030 1.243 .070 .311 1.757 1.153 1.084 1.961 .172 .635',
'.481 .922 1.073 .067 .268 1.516 1.063 .934 1.526 .207 .576',
'.483 .824 .930 .067 .221 1.312 .981 .806 1.186 .261 .518',
'.485 .730 .806 .067 .182 1.172 .922 .719 1.039 .312 .479',
'.486 .669 .732 .067 .160 1.088 .880 .665 .990 .345 .459',
'.487 .634 .693 .067 .147 1.051 .864 .642 .964 .364 .447',
'.487 .618 .674 .067 .142 1.037 .857 .633 .954 .373 .443']
D0=q(1);k0=None;G0=None;ell0=None
for i,row in enumerate(rows):
 g,rho,w,zeta,u,capG,capT,capL,capK,floorE,capD=map(q,row.split())
 if i:
  e=B*B*k0;cs=e*D0;om=q(0) if i<4 else q('.33')
  Rp=G0-g+(2-g)*e-2*(g-e)*om-(g+ell0*G0)*om*om
  Jr=B*(1+rho*rho-q('.22')*rho)/((1-cs)*(rho-g*B));pmax=G0*D0
  cen=rho-B*(1+om)*(1-ell0*pmax)
  mar=cen*cen-Jr*((1-g)*om*om+(Rp/G0)*pmax)
  der=2*cen*B*(1+om)*ell0-Jr*Rp/G0
  assert mar>q('.0000256') and der<0
  wreq=(max(g*B+cs/(g*B),rho+cs/rho)-q('.22')*cs)/(1-cs)
  assert wreq<w
  ureq=B*min(w,w+g*B-w*g/G0*(1-e/(g*g*(1-cs))))
  assert ureq<u
  print('geometric',chr(65+i),'rho margin',mar,'w,u',wreq,ureq,flush=True)
 C=q('.208') if i<5 else q('.201')
 A=(1-C*xi/2)*(1-u-zeta);H=(1-C*xi/2)*(1-u)-C/(2*xi)
 z1=4*A/(3*A+m.sqrt(9*A*A+8*A*(H-A)))
 z2=2*A/(2*A+H+m.sqrt((2*A+H)**2+4*A*(H-A)))
 f=lambda z:2*z*(1-z)/(A+(H-A)*z)**2
 gp=1/(2*A*H);lp=z1*f(z1);hp=(1-z2)*f(z2)
 rG=m.sqrt(gp/2);aa=1-rG*C*C/8
 tp=((rG*C+m.sqrt((rG*C)**2+4*aa*rG))/(2*aa))**2
 cstar=(k0*B*B*D0) if k0 is not None else None
 K1=min(q('2.06'),(1+rho*rho-q('.22')*rho)/(1-cstar)) if cstar is not None else q('2.06')
 c1=B*B*D0*hp/q('.40');delta=K1*K1*ss**q('2.5')*rho*m.sqrt(c1)/2
 psi=(1-B*B*lp/2)/8-(K1*ss/16)*(2*B*m.sqrt(lp/2)+m.sqrt(B*gp*rho))**2
 m1=q('.967')-B*B*q('.40')/32*(2*(1+B*B/4)*(1+delta)+B/2)**2
 coef=q('.40')*(m1+2*(A-H));gg=q('1.20')-2*H
 if gg>=0: kp=(q('.5')+gg*gp-q('.40')*psi)/coef
 else: kp=(q('.5')+gg*g-q('.40')*psi)/(coef+gg*(2-g)*B*B)
 z0=H*H*(g-(2-g)*B*B*kp)/2
 if i<2: P=(1-u-zeta)/(1+s0*min(q('1.65'),B+m.sqrt(tp*D0/q('.454'))))
 else:
  mm=(g/G0)*(1-(k0*B*B)/(g*g*(1-cstar)))
  P=1-(s0+B)/(1+s0*w)*(w+(g*B-w*mm)/(1+s0*g*B))-B*(1-z0)/s0*((1+s0*B)**2/(1+q('.41')*s0*B)**2-1)
 ell=(P+B*z0/q('.636'))/(1+B/q('.636'))
 rr=min(gp-g+(2-g)*B*B*kp,(g-B*B*kp)/m.sqrt(ell))
 dp=(1-g)*rr/((g-B*B*kp)**2+(g+ell*(rr+g-(2-g)*B*B*kp))*rr)
 vals=[gp,tp,lp,kp,ell,dp];caps=[capG,capT,capL,capK,floorE,capD]
 ok=[vals[j]<caps[j] if j!=4 else vals[j]>caps[j] for j in range(6)]
 print(chr(65+i),*[m.nstr(v,14) for v in vals],ok,flush=True)
 assert all(ok)
 D0=capD;k0=capK;G0=capG;ell0=floorE
