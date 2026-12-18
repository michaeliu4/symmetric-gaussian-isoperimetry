"""Exact directed-integer anchors for the remaining old support implications."""
from pathlib import Path
exec(Path('anchors.py').read_text().split('for r,sgn')[0])
def above(a,b,label):
 a,b=I(a),I(b);assert a.lo>b.hi,(label,a,b);print(label,a,flush=True)
def below(a,b,label):
 a,b=I(a),I(b);assert a.hi<b.lo,(label,a,b);print(label,a,flush=True)
def g(a):
 f,rho=chi(1,a);return I(a)*rho/f
def j0(n,t):
 r=sqr(t);f,rho=chi(n,r);return f/(r*rho)
def kernel(n,b,r,divide=True):
 b,r=I(b),I(r);rr=pressure_r(n,b);ff,pp=chi(n,rr);f,p=chi(n,r)
 J=(pp-p+b*(ff-f))/p
 return J/(r-rr)**2 if divide else J
# Short-pole contradictions: increasing lower bound against trace or Cauchy.
for tag,n,a,mu0,y0,B0,brackets,M,beta in [
 ('R055',3,'1.35','.95','.236','2.536',[('1.873','1.912'),('1.912',None)],'.528','.5072'),
 ('R049',3,'1.28','.932','.2122','2.5552',[('1.8237','1.85'),('1.85','1.875'),('1.875',None)],'.5756','.51104'),
 ('R051',3,'1.21','.913','.1909','2.5763',[('1.7719','1.82'),('1.82','1.84'),('1.84',None)],'.6182','.51526'),
 ('R053',4,'1.6','.884','.2365','2.4019',[('2.208',None)],'.2905',str(Fraction('2.4019')/6)),
 ('R056',4,'1.52','.87','.2179','2.4099',[('2.166','2.20'),('2.20',None)],'.3463',str(Fraction('2.4099')/6)),
 ('R058',4,'1.40','.848','.1899','2.433',[('2.091','2.14'),('2.14','2.159'),('2.159',None)],'.4303','.4055')]:
 for lo,hi in brackets:
  U=I(lo);low=g(a)*j0(n,n-1+I(mu0)*U)
  if hi:
   upper=1-(n-1)*I(mu0)*(1+2*I(y0))/(I(B0)*I(hi))
  else:
   m,b=I(M),I(beta);upper=(b*m+sqr((b*m)**2+4*m*(1-m)/(U*U)))/2
   above(2*b*b*m+4*(1-2*m)/(U*U),0,tag+' Cauchy radicand monotonicity')
  above(low-upper,0,tag+' short pole margin '+lo)
# Special short-axis R54.
above(g('1.2'),'.60536','R054 strip factor')
U=I('1.7469');L=I('.60536')*(U*j0(3,2+I('.896')*U)+I('.039')*(2+I('.896')*U-U*U))
above(L,'.8169','R054 Jensen comparison')
for u in ['1.7265','1.943']:
 t=2+I('.896')*I(u);J=j0(3,t);above(J,'.75','R054 J lower');below(J,'.81','R054 J upper')
 derivative=(1-(3-t)*J)/(2*t);below(derivative,'.22','R054 J derivative')
# Pressure-kernel endpoint bounds supporting monotonicity and chords.
for n,b,r,cap in [(4,'.870','3.2','1.523'),(4,'.870','3.55','2.479'),(4,'.848','3.2','1.5404'),(4,'.848','3.7','3.2561'),(4,'.848','4.1','7.5886')]:below(kernel(n,b,r),cap,'kernel j '+str((n,b,r)))
above(kernel(4,'.884','3.38'),'1.902','T070 high j lower')
for n,b,r,cap in [(4,'.884','3.5','3.664'),(3,'.95','3.1','2.265'),(3,'.932','3.36','5.232'),(3,'.913','3.45','7.148'),(3,'.896','3.55','10.075'),(3,'.877','3.45','7.563')]:below(kernel(n,b,r,False),cap,'kernel J '+str((n,b,r)))
# R47/R55, R49/R58 and R51/R60 moment anchors.
def D(a,U):return pressure_r(3,I(a)*I(U))-I(U)
def V1(B,b,U):U=I(U);return ((I(B)-2)*U*U-I(b)*U)/2
def V2(n,w,U):U,w=I(U),I(w);return U*U*((n-1)*w-w*w*U*U)/(2*(n-1)+U*U)
below(D('.5072','1.873'),'.094','R055 D');below(2-I('.4928')*I('1.873')**2,'.272','R055 EG+V')
below(V1('2.536','.95','1.885'),'.058','R055 V1');below(V2(3,'.4928','1.885'),'.058','R055 V2')
for v in [V1('2.5552','.932','1.8345'),V2(3,'.48896','1.8345')]:below(v,'.07936','R049 split V')
below(D('.51104','1.8345'),'.1242','R049 split D')
U=I('1.7719');w=I('.48474');Z=2*w-w*w*U*U
vv=I('.039')*D('.51526',U)**2+I('.013')*Z+(I('.026')-I('.052')/(U*U))*V1('2.5763','.913',U)
below(vv,'.005054','R051 first budget')
below(I('.039')*(D('.51526','1.78')**2+V2(3,'.48474','1.78')),'.00495','R051 second budget')
below(D('.51894','1.7265')**2+V2(3,'.48106','1.7265'),'.15828','R061 budget')
# Rank-four moment endpoints.
below(3-(1-I('2.4019')/6)*I('2.208')**2,'.0764','R053 EG')
below(V1('2.4019','.884',sqr(5)),'.01641','R053 V')
below(I('.01641')+(sqr(5)-I('2.15'))**2,'.024','R053 shifted moment')
for U in ['2.1329','2.221']:
 u=I(U);z=I('.018')*(3-I('.5968')*u*u)+I('.031')*(I('.4192')*u*u-I('.86')*u)+I('.08')*(u-I('2.15'))**2
 below(z,'.00741','R058 corrected budget '+U)
for z in [V1('2.4192','.86','2.167'),V2(4,'.5968','2.167')]:below(z,'.05245','R058 upper V')
below(pressure_r(4,'.860'),'2.215','T072 radius upper')
# G054 exterior defect bounds and polar gain.
r=I('1.943');f,rho=chi(1,r);M0=(1-f)/rho;M1=1-r*M0;M2=M0-r*M1;M3=2*M1-r*M2
above(M1,'.16351','G054 M1');above(M2,'.11278','G054 M2');above(M3,'.10787','G054 M3')
f,rho=chi(1,'1.919');below((1-f)/rho,'.435','G054 M0')
rr=I('1.932');above(I('.877')*I('.11278')/(2*rr*rr)+(rr+I('.877'))*I('.10787')/(3*rr**3),'.027','G054 W1')
above((I('.11278')+I(Fraction(2,3))*I('.11278')**2/I('.435'))/(rr*rr),'.035','G054 W2')
num=I('.16351')+2*I('.11278')/rr+I('.10787')/(rr*rr)+2*I('.16351')/(rr*rr)+2*I('.11278')/rr**3
above(num/(1+2/I('1.919')**2),'.27','G054 minus Lprime')
f,rho=chi(3,pressure_r(3,'.896'));below(1/I('1.56528')-(1-f)/rho,'.00525','G054 hazard deficit')
for dd,vv in [(Fraction(0),Fraction(0)),(Fraction('.00525')/Fraction('.055'),Fraction('.8')*Fraction('.00525')/Fraction('.055')),(Fraction('.00525')/Fraction('.027'),Fraction(0))]:
 for s in [1,3]:
  d,v=I(dd),I(vv);gain=s*(I('.3537')-I('.08')*d+I('.11')*v-I('.3484'))+I('.25')*(I('.159')-(I('.382')-d)**2-v)
  above(gain,'.00018','G054a gain')
above(I('.70626')/I('.4598')*g('1.22'),1/(2-I('.896')),'G054 short pole')
print('OLD SCALAR AND SHORT-POLE ANCHORS PASS',flush=True)
def cost(n,b):
 b=I(b);r=pressure_r(n,b);f,rho=chi(n,r);return rho+b*(f-I('.5'))
for b,lo in [('.86','.00406'),('.87','.00424'),('.884','.00449')]:above(cost(4,b)-cost(2,b),lo,'rank4 pressure gap '+b)
for b,lo in [('.774','.655'),('.803','.665'),('.831','.67438')]:above(chi(2,pressure_r(2,b))[0],lo,'contact join mass '+b)
for b,cap in [('.77','.77124'),('.78','.7632')]:
 f,rho=chi(2,pressure_r(2,b));below(rho/f,cap,'short support p0 '+b)
for r0,cap in [('1.4789','.335017469'),('1.498','.325627236'),('1.45891','.345000576'),('1.4589','.34500561')]:below(expneg(I(r0)**2/2),cap,'discounted anchor '+r0)
print('ALL CONTINUATION ANCHORS PASS',flush=True)
