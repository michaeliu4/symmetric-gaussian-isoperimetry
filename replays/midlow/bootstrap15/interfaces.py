from fractions import Fraction as F
from math import isqrt,prod
import json
def q(v):return F(str(v))
def lo(x):return F(isqrt(x.numerator*10**30//x.denominator),10**15)
def hi(x):return lo(x)+F(1,10**15)
def show(name,**kw):print(name,json.dumps({k:float(v) for k,v in kw.items()}),flush=True)

# V194 at the k15 pressure, without importing its older pressure aperture.
b=q('.262');C=q('6.004')
assert (1-b*b/4)*C>1+2*hi(C)
mom=[prod(F(2*i-1)/(1-b*b/F(4*(2*i-1))) for i in range(1,j+1)) for j in [2,4,8]]
assert all(v<c for v,c in zip(mom,map(q,['3.07','109','2098965'])))
show('V194 position moments',m4=mom[0],m8=mom[1],m16=mom[2])

for ss,GG,BB,aa,cmin,lmin in [('5','2.106','1.18','.2226','.425','.174'),('3.52','2.084','1.074','.244','.502','.260')]:
 ss,GG,BB,aa,cmin,lmin=map(q,[ss,GG,BB,aa,cmin,lmin]);ep=q('.06663')
 C=q('1.003')*(1/GG+(2/GG-1+1/BB)*(q('.2591')/GG)**2/q('1.018'))
 U=(2*BB+ep)/(2-(BB+2*ss)*ep)
 V=(38*ep+4+2*ep*(1+ss))/(2-(BB+2*ss)*ep)
 w=(C-q('.328')*ep*U)/(1+q('.2581')*C)
 z=(C*ep+q('.328')*ep*V)/(1+q('.2581')*C)
 rho=aa/q('.2581')*(1+aa/q('.2581')-q('.262')*aa)
 cc=rho*q('.586')*w/(q('.262')+q('.586'));ll=rho*(aa-q('.76')*z)/(q('.262')+q('.76'))
 assert cc>cmin and ll>lmin;show('V217 Cayley return',constant=cc,linear=ll)
assert 5/q('1.425')<q('3.52')
assert 5/(q('1.502')*q('20.003')-5)<q('.20')
h=q('1.34');term=F(1);Mh=term
for i in range(1,11):term*=h*h/(2*i+1);Mh+=term
Mh+=2*term*h*h/23
width=q('.26')*(1+(h*h-q('.2591')/q('.84'))*Mh)+3*q('.262')**2*(Mh-1)**2/(16*h*h)
assert width<q('.994');show('V217 width',upper=width)
for j,cap in [(0,q('.62')),(1,q('.66'))]:
 vals=[v/(q('.74')+q('.2591')*v)+q('.0147')/v*(1/q('.60')+j/(1-q('.84')*q('.262'))) for v in map(q,['.121','.475'])]
 assert max(vals)<cap;show('V217 covariance return',j=j,maximum=max(vals))

# Explicit substitutes for the unlisted .66/.69 signed tilt bounds.
g17=q('.50468')-q('.0172')*(q('.65')+q('2.45')*(q('.9854')-q('.65')))
g18=q('.5059')-q('.0172')*(q('.63')+q('2.22')*(q('.9854')-q('.63')))
assert q('1.36')*(1-min(g17,g18))<q('.71')
c17=q('.443')+hi(q('.29')*q('.44'));c18=q('.443')+hi(q('.185')*q('.44'))
assert c17<q('.81') and c18<q('.73')
C217=q('1.29')+q('1.40')*b*(1/q('.16625')+q('.28'))+2*b*q('.71')*q('.81')
Ct17=q('.216')/q('1.3')+q('.28')/30+b*(q('.70')+q('.71')/30)
C218=q('1.185')+2*q('.67')*(1/q('.63')+b*(q('.431')-q('.2591')))+2*q('.71')*b*q('.73')
Ct18=q('.212')/q('1.26')+(q('.431')-q('.2591'))/30+b*(q('.67')+q('.71')/30)
assert C217<q('4.05') and Ct17<q('.42') and C218<q('3.78') and Ct18<q('.36')
show('T217 T218 clarified tilt costs',C217=C217,Ct17=Ct17,C218=C218,Ct18=Ct18)
Co17=b*b*47*q('.36')**2+q('.402')+q('.29')+2*b*q('.04')*hi(q('.29'))+q('1.32')**2*b*b+q('1.36')**2*q('.44')*(q('.29')+b*b)
Co18=b*b*47*q('.30')**2+q('.58')*q('.356')+q('.185')+q('.04')*b*hi(q('.185'))+q('1.34')**2*b*b+q('1.36')**2*q('.44')*q('.14')
assert Co17<q('1.65') and Co18<q('.94')
show('T217 T218 tracefree costs',Co17=Co17,Co18=Co18)

# V221's actual eight inverse rows; reproduce upstream coefficients, not only printed quartics.
table=''' .2056 .5851 .0532 .0561 .1749 1.46
.214 .5746 .0554 .0570 .1947 1.58
.2175 .5680 .0563 .0577 .1923 1.51
.220 .5630 .0570 .0582 .1863 1.42
.222 .5568 .0575 .0589 .1814 1.36
.2245 .5507 .0581 .0595 .1750 1.28
.227 .5424 .0588 .0604 .1683 1.21
.2305 .5237 .0597 .0626 .1586 1.13'''
rows=[list(map(q,l.split())) for l in table.splitlines()];n=q('.285');M=q('2.267');X=q('2.425')
for i,(a,m,tm,tp,c,x0) in enumerate(rows):
 u=rows[i+1][0] if i+1<len(rows) else q('.2386')
 Q=min(q('.0835')*(24*u*u+b*u-1),q('.386')*(q('.2581')-a))/2
 assert m<=q('.2591')/(u*(2+2*Q+b*u))
 assert c**4>=3*q('7.42')*Q*Q
 assert tm<=a*q('.2591') and tp>=u*b
 D0=1+tm*m;Dm=D0-(1-2*tm*m)*n
 cn=D0/(2*n)*(Dm**-2-D0**-2)
 k0=(M-m)/(4*(1-n)*Dm*Dm)
 h=m/(1+tp*m);g1=3*m/(1+tp*m)**2;g2=3*m*(1-2*tp*m)/(1+tp*m)**3
 assert g2>k0 and g1>c*cn*X
 loss=g2*k0*(tp*c*X)**2/(g2-k0)
 coeff=[h-loss,-c/D0,g1*a*a,-c*cn*a*a,g2*a**4]
 coeff=[F((v*100000).__floor__(),100000) for v in coeff]
 d2=2*coeff[2]-(6*coeff[3])**2/(4*12*coeff[4]);assert d2>q('.108')
 val=sum(cj*x0**j for j,cj in enumerate(coeff));der=sum(j*cj*x0**(j-1) for j,cj in enumerate(coeff) if j)
 floor=val-der*der/(2*d2);assert floor>1/q('2.44')
 show('V221 inverse row',row=i,a=a,floor=floor,slope=der,d2=d2)

# Separate ordinary centered and projected caps from V206; no replacement of 1.62 by 1.64.
s=q('.830');a=q('.2056');m=q('.523');c=q('.201');kappa=q('1.575');hh=q('1.069');delta=q('.110');tp=q('.06252')
A=hh*hh+2*kappa*delta+delta*delta;DD=A*a*a+(2*delta-A*tp)*a/q('.64')
assert DD>0
ordinary=(A/s)*(1+c*c/(s*DD));projected=ordinary/(1+q('.0085')*(1+s*DD/(c*c)))
assert ordinary<q('1.64')**2 and projected<q('1.62')**2
show('V221 centered/projected',ordinary_squared=ordinary,projected_squared=projected)

for label,s,a,m,c,normal,Mplus,kap,hh,delta,tp,bound in [
 ('V218','.845','.2226','.481','.147','.62','2.134','1.4665','1.001','.0665','.06765','1.375'),
 ('V221','.830','.2056','.523','.201','.64',str(F(4910,2056)),'1.575','1.069','.110','.06252','1.64')]:
 s,a,m,c,normal,Mplus,kap,hh,delta,tp,bound=map(q,[s,a,m,c,normal,Mplus,kap,hh,delta,tp,bound])
 dh=(1/s-q('.982'))/(2*lo(q('.982')/s))
 cross=lo(m/(a/normal-2*m*a*a));ratio=normal/(a*cross)
 sector=(Mplus-m)/(2*lo(m*Mplus))*dh+c*ratio*hi(1+dh*dh)
 assert sector<(q('.408') if label=='V218' else q('.544'))
 A=hh*hh+2*kap*delta+delta*delta;DD=A*a*a+(2*delta-A*tp)*a/normal
 n2=A/s*(1+c*c/(s*DD));assert n2<bound*bound
 show(label+' sector and norm',sector=sector,norm_squared=n2)

# Centering extensions use the actual beta/B^2, and a single radial credit.
assert q('.19')/q('1.085')**2<q('.17')
assert q('.08')<q('.21')/q('1.345')**2 and q('.21')/q('1.16')**2<q('.16')
zero=2*q('.85')*(q('3.66')/32)**2*q('2.018')/(1-q('.55')**2)
other=2*q('.85')*q('2.018')/32**2+2*q('.16')*(q('1.106')**2/4)/q('1.90')
assert zero<q('.06435') and other<q('.056')
for d,aa in zip(range(25,29),map(q,['.22306','.21952','.21619','.21296'])):
 bb=q('.26195');split=bb/aa;D=d*aa*aa+bb*aa-1
 charge=q('.06435')*D*split**4
 assert charge<q('.048')
 assert 2*d*bb*bb+3*bb*bb*split-4*split*split<0
 show('U2 charge',d=d,charge=charge)
show('zero cross mean charge',zero=zero,other=other)

# Heavy normal columns: lower bounds use directed square roots, upper bounds exact.
for label,X,cuts,rank,jj in [('V221','2.425',['.2056','.213','.22015'],24,'.320'),('V224','2.61',['.1948','.201','.204','.206','.208','.210','.2125'],28,'.315')]:
 X=q(X);cuts=list(map(q,cuts));jj=q(jj);P=q('.262')
 def ml(a):return X*(lo(1-(1-P*P/4)*X*X*a*a)-P*X*a/2)
 for l,u in zip(cuts,cuts[1:]):
  mu=ml(u);lower=mu/(P*(1-l*l*mu))*(ml(l)/(1-X*X*l*l)-1)**2
  D=rank*u*u+P*u-1
  Lam=q('.423')*(q('.2581')-u) if label=='V221' else min(q('.0845')*D,q('.392')*(q('.2581')-u))
  upper=(q('.604')*D+jj*Lam/q('.2591')**2)/(u**3)
  assert lower>upper
  show(label+' heavy column',l=l,u=u,lower=lower,upper=upper,gap=lower-upper)
 if label=='V221':assert ml(cuts[0])+P*X*X*cuts[0]<q('2.267')

# V217's pre-spectral normal cap and its two closing branches.
P=q('.262');a=q('.2445');m=q('.4058');c=q('.5485')
lower=m*(c-a)**2/(P*(1-m/q('4.234')))
upper=q('.604')*q('.20')+q('.320')*q('1.87')*(q('.2581')-a)/q('.2591')
assert lower>q('.158') and lower>upper
assert -2*m*(c-a)/(P*(1-m/q('4.234')))+q('.320')*q('1.87')/q('.2591')>0
show('V217 normal cap',lower=lower,upper=upper)
print('All exact bootstrap interface checks PASS')
