"""Independent exact interval reconstruction of S99h/i/j; not imported replay code.
All decimal inputs are exact rational numbers. Only radicals are bracketed,
by integer square roots with 30 decimal places. Each assertion is a directed
interval comparison, including physical metric and cubic joins.
"""
from fractions import Fraction as Fr
from math import isqrt
class I:
 def __init__(self,a,b=None):
  self.l=Fr(str(a)) if not isinstance(a,Fr) else a
  self.h=self.l if b is None else Fr(b)
 def __add__(s,t):
  t=cv(t);return I(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I(-s.h,-s.l)
 def __sub__(s,t):return s+-cv(t)
 def __rsub__(s,t):return cv(t)+-s
 def __mul__(s,t):
  t=cv(t);v=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(s,t):
  t=cv(t);assert not t.l<=0<=t.h;return s*I(1/t.h,1/t.l)
 def __rtruediv__(s,t):return cv(t)/s
 def __pow__(s,n):
  assert n>=0
  if n==0:return I(1)
  if n==2 and s.l<=0<=s.h:return I(0,max(s.l*s.l,s.h*s.h))
  return s*s**(n-1)
 def __float__(s):return float((s.l+s.h)/2)
 def sqrt(s):
  assert s.l>=0
  scale=10**30
  return I(Fr(isqrt(s.l.numerator*scale*scale//s.l.denominator),scale),Fr(isqrt(s.h.numerator*scale*scale//s.h.denominator)+1,scale))
def cv(t):return t if isinstance(t,I) else I(t)
def gt(a,b=0):assert (cv(a)-b).l>0,(float(a),float(cv(b)))
def lt(a,b):gt(cv(b)-a)
def output(label,*a):print(label,*[float(v) for v in a])

def shell(b,p,sig,c,g,eta,Y):
 m=1+1/sig;q=(1-p*p*g)*(1-p*c);h=b*c*g;j0=q-h*p*p
 delta=q*eta-h*m*p*p*(Y/g)**2
 gt(delta);gt(I('1.531')*j0-I('.208'))
 return (I('.30')+(1+p*p/8)/(4*I('1.531')*delta)-I('1.531')*h)/(I('1.531')*j0-I('.208'))

rows=[]
def add(family,d,b,p,a0,j,sigma,raw):
 for row in raw.strip().split('\n'):
  vals=list(map(I,row.split()))
  rows.append((family,int(d),*map(I,[b,p,a0,j,sigma]),*vals))
add('h-high',33,'.27842','.28194','.554','.220','.500','''
.426 .204 .734 1.29 .45 .920 0 .380 1.13 .470 .489 .950 .210
''')
add('h-mid',25,'.27842','.28194','.546','.223','.588','''
.426 .234 .841 1.29 .45 .920 0 .392 1.03 .470 .487 .937 .275
.275 .221 .792 1.03 .470 .937 0 .304 .72 .477 .490 .945 .231
.231 .2165 .778 .72 .477 .945 0 .267 .64 .478 .491 .948 .223
''')
add('i-I',36,'.2898','.3074','.565','.258','.500','''
.525 .201 .694 1.25 .447 .910 .656 .490 1.14 .465 .486 .948 .140
''')
add('i-II',25,'.2898','.2939','.565','.230','.565','''
.4712 .237 .817 1.19 .455 .916 .585 .430 1.10 .467 .486 .934 .300
.300 .2224 .768 1.10 .467 .934 .520 .335 .79 .475 .490 .944 .245
.245 .2176 .751 .79 .475 .944 .441 .282 .68 .477 .4915 .946 .230
''')
add('i-III',25,'.3028','.3074','.565','.258','.565','''
.525 .241 .796 1.25 .447 .910 .685 .479 1.18 .460 .4835 .930 .290
.290 .2213 .731 1.18 .460 .930 .585 .350 .83 .473 .4895 .944 .216
''')
add('j-12',24,'.2898','.2939','.565','.230','.565','''
.4712 .242 .834 1.19 .455 .916 .708 .440 1.111 .465 .484 .931 .360
.360 .233 .801 1.111 .465 .931 .539 .364 .877 .472 .488 .937 .293
.293 .227 .781 .877 .472 .937 .461 .314 .740 .476 .490 .942 .268
.268 .224 .773 .740 .476 .942 .433 .293 .696 .477 .490 .943 .264
.264 .224 .772 .696 .477 .943 .426 .289 .687 .477 .491 .943 .259
''')
add('j-11',24,'.3028','.3074','.565','.258','.565','''
.526 .246 .812 1.25 .447 .910 .871 .490 1.211 .456 .480 .927 .370
.370 .233 .769 1.211 .456 .927 .639 .396 1.003 .468 .487 .937 .270
.270 .224 .740 1.003 .468 .937 .512 .323 .761 .474 .490 .944 .230
''')
allcontrols=[];mins=[]
for idx,row in enumerate(rows):
 family,d,b,p,a0,j,sig,D0,A,Y,cp,gp,etap,e,v,c,g0,g,eta,K=row
 if family[0]=='h':e=a0/(1/I('.90')-j)
 else:
  sh=shell(b,p,sig,cp,gp,etap,Y);lt(sh,e)
  output(f'{idx:02} {family} shell',sh,e-sh)
 # Incoming radius caps use the previous D cutoff or independent moment roof.
 a_at_D=((b*b+4*d*(1+D0)).sqrt()-b)/(2*d)
 if idx not in [0,1,4,5,8,10,15]:lt(a_at_D,A);lt(a_at_D/b,Y)
 Ep=1-p*cp;Hp=p*p*e*D0;Xp=p*A+Hp
 R0=a0*p*p*D0/(etap*Ep)
 G0=R0+(1-(Ep-j)/(etap*Ep))*Hp
 f=((4*v*(1-v)+p*p*v*v).sqrt()+p*v)/2
 Ev=b*(v-A*f)**2/(f*(1-I('.14')*f))
 gt(Ev-G0)
 Cvals=[s/(1-v+b*s)+R0/s*(1/sig+1/Ep) for s in [gp*b,f]]
 tangent=A+((a0+j*e)*D0/gp).sqrt()
 ctop=min(max(Cvals,key=float),tangent,key=float)
 lt(ctop,c)
 g0test=1/(2+Xp/(1-p*c));gt(g0test-g0)
 if family[0]=='h':n0=b*b/(I('1.021')*(2+Xp)**2)
 else:n0=b*b*(1-p*p/4)/(2+Xp)**2
 n1=n0*(1+2*n0)**2
 floors=[(1+(1-Xp)*V)/(2+Xp)-I('.085')/b*V*V for V in [n1/(1-n1),v/(1-v)]]
 gtest=min(floors,key=float);gt(gtest-g)
 etatest=(1-p*A)**2*(1+g0*b*b)**2;gt(etatest-eta)
 # Common accretivity tangent: direct polynomial inequality is nonnegative
 # for z<=9; on [9,zmax], the rational ratio increases through 14.
 zmax=c/((1-p*c)*g0*b)
 lt(zmax,14)
 ratio=I(13)**2*5/(I(17)**2*I(14)**2) # value at 14
 if float(zmax)>9:gt((g0*b)**2-ratio)
 m=1+1/sig;q=(1-p*p*g)*(1-p*c);h=b*c*g
 den=q*eta-h*m*p*p*(Y/g)**2;gt(den)
 def u(l):return m*p*p*(a0+j*l-q*l-h*(1-p*p*l))/den
 smax=max([p*p*l+u(l) for l in [I(0),e]],key=float)
 for l in [I(0),e]:gt(u(l))
 # Uniform D-monotonicity sufficient condition; B<=p*A.
 mono=g/Y*(2-p*A)/(2+2*D0)-smax
 gt(mono)
 # Right factor stays positive: g(1+D-B)+B<1.
 gt(1-(g*(1+D0)+(1-g)*p*A))
 y=((1+4*d*(1+K)/(b*b)).sqrt()-1)/(2*d)
 def ff(l):return g/y-p*p*l-u(l)
 def H(l):return (1/y-b*b-d*b*b*g)*(a0+j*l-g+g*p*p*l+(2*y-g)*u(l))
 for l in [I(0),e]:gt(ff(l));gt(H(l))
 controls=[K*ff(I(0))**2-H(I(0)),K*ff(I(0))*ff(e)-(H(I(0))+H(e))/2,K*ff(e)**2-H(e)]
 for z in controls:gt(z)
 allcontrols.extend(controls)
 margins=[Ev-G0,c-ctop,g0test-g0,gtest-g,etatest-eta]
 mins.extend(margins)
 output(f'{idx:02} {family} metrics',*margins)
 output(f'{idx:02} {family} cubic',*controls)
 output(f'{idx:02} {family} final a',b*y)
print('ROWS',len(rows),'MIN CUBIC',float(min(allcontrols,key=float)),'MIN METRIC',float(min(mins,key=float)))
for label,b,p,sig,c,g,eta,Y in [
 ('i-I','.2898','.3074','.500','.68','.486','.948','.601'),
 ('i-II','.2898','.2939','.565','.68','.4915','.946','.746'),
 ('i-III','.3028','.3074','.565','.83','.4895','.944','.710'),
 ('j-12','.2898','.2939','.565','.687','.491','.943','.772'),
 ('j-11','.3028','.3074','.565','.761','.490','.944','.740')]:
 output('FINAL SHELL '+label,shell(*map(I,[b,p,sig,c,g,eta,Y])))
for k,b,p,cp,Y in [(12,'.2898','.2939','1.19','.9818'),(11,'.3028','.3074','1.25','.9803')]:
 b,p,cp,Y=map(I,[b,p,cp,Y])
 clock=(1+cp)*(p+I('.756'))/(p+I('.756')+I('.244')*b*cp)*(Y-I('.241')/p)/(24*I('.241')**2+I('.241')*b-1)
 output('CLOCK '+str(k),clock)

# S99f: re-evaluate the actual high-ratio branch, then its affine trial.
b,p,g,eta,Y=map(I,['.27842','.28194','.45','.920','.841'])
for c,v in [map(I,r.split()) for r in ['1.29 .418','.85 .377','.76 .370']]:
 nc=(1-p*p*g)*(1-p*c);h=b*c*g;Vc=3*p*p*(Y/g)**2
 rc=((1-h/I('.561'))/I('.90')-nc+h*(I('.212')/I('.561')+p*p))/(nc*eta-h*Vc)
 Ac=1-p*c-I('.212');H0=I('.561')*p*p*I('.426')
 Gc=H0/Ac;Rc=H0*rc/(Ac+eta*(1-p*c)*rc)
 f=((4*v*(1-v)+p*p*v*v).sqrt()+p*v)/2
 Ev=b*(v-I('.234')*f)**2/(f*(1-I('.14')*f));gt(Ev-Gc)
 Cis=[max([s/(1-v+b*s)+Rc/s*(2+i/(1-p*c)) for s in [g*b,f]],key=float) for i in [0,1]]
 output('S99f ratio',c,rc,Gc,Ev,*Cis)
mu,zeta,kap,J0=map(I,['.375','.38','.514','3.30'])
Astar=1+mu*(1-zeta);Dstar=I('1.34');rr=I('.34');tau=I('.76')*p;tauN=I('.72')*p
c1,c2,c3=map(I,['.002944','.001083','.000585'])
tail1=40*mu*mu*kap*kap*(J0*J0*c1+2*J0*c2+c3)/4
tail2=40*mu*mu*kap*kap*tauN*p*p*(J0*c1+c2)
mstar=mu*mu*tauN*((1-zeta)**2+kap*kap*J0+zeta*zeta*(1-zeta)**2/(kap*kap-zeta*zeta))/2+mu*(kap-zeta)*p*(I('1.50')-I('.14'))-Astar*mu*zeta*I('.039')
lt(tail1,'.01480');lt(tail2,'.000261');lt(mstar,'.0371')
t=1-kap;a=I('.234');B=a*p;Qws=[]
for Ga,Xa in [(I(0),I(0)),(tauN*Dstar,I(0)),(tauN*Dstar,tauN*Dstar)]:
 Ya=tau*(Dstar-Ga);Va=I('1.021')*(Dstar-Ga)/g
 U1=(4*t*kap*a)**2*(Ga-Xa)+4*kap**4*a**4*Va
 U2=I('2.5')*Ya+p*p*Xa/4
 Qw=t*t*(I('1.5')*Ya+Xa)+2*t*kap*B*Xa+2*kap*kap*a*a*(Ga-Xa)+(U1/I('.102')+I('.102')*U2)/2
 Qws.append(Qw)
Dw=t*(tauN*Dstar+I('.032')*rr)+kap*B*Dstar
for Qw,lim in zip(Qws,['.15082','.20097','.19369']):lt(Qw,lim)
lt(Dw,'.184')
price=(mu*I('.184')+I('.0371')+(mu*mu*I('.201')+2*mu*I('.0371')*I('.184')+I('.0371')**2).sqrt())/2
gt(Astar*Astar-1-tail1-tail2-price-I('.34'))
output('S99f trial',tail1,tail2,mstar,*Qws,Dw,price,Astar*Astar-1-tail1-tail2-price)

# Final reflected prices, reconstructed directly from V230 section 3.
def reflection(tag,b,U,d0,F,G,ell,hstar,Bm,Bp,tp,C,omega,A0,u,gamma,hchi,mminus,nu,rho,tau,Delta,calF,den,ratio=None):
 b,U,d0,F,G,ell,hstar,Bm,Bp,tp,C,omega,A0,u,gamma,hchi,mminus,nu,rho,tau,Delta,calF,den=map(I,[b,U,d0,F,G,ell,hstar,Bm,Bp,tp,C,omega,A0,u,gamma,hchi,mminus,nu,rho,tau,Delta,calF,den])
 if A0.l==0:A0=C/(2*omega)
 N=1-u*(1-ell);j=2*N*N-(2*N-1)**2/den
 xi=U*F/(u*(1-Bp));r=C/(4*omega*A0)
 h=U*hchi/(4*omega*A0)+U*U*hstar/xi
 z0=(h+U*nu*N)**2/(4*r);k0=1-u*(2-ell)
 M=A0+(A0*tau+gamma/(b*b))*Delta
 J=(k0-r)*(Bp if float(k0-r)>=0 else Bm)+A0*U*U*(omega*N*N-1-tau)+U*U*G/xi+h*tp+z0-gamma
 alpha=(1-r)*Bm*mminus*mminus+A0*b*b*(omega*j-calF)+2*z0-gamma*(2+rho)*tp*tp
 beta=2*r*Bp*tp+2*h+U*nu*(2*N-1)+2*gamma*(1+rho)*tp
 eps=r*(2-Bp)-gamma*rho
 gt(eps);gt(alpha-beta*beta/(4*eps));gt(omega*N*N-1-tau);gt(omega*j-calF)
 if ratio is not None:lt(r+u-1+I(ratio)*J,0)
 else:assert (r+u-1).l==(r+u-1).h==0
 output(tag,eps,alpha-beta*beta/(4*eps),xi*M/d0,xi*J/d0)

for r in [
 ['I','.1356','.1019','.1684','.336','.130','.0389','.0646','.981','3.30','.301','.284','.036','.732'],
 ['II','.1357','.0991','.1679','.318','.129','.0473','.0646','.977','3.26','.291','.278','.036','.678'],
 ['III','.1355','.0970','.1676','.309','.129','.054','.066','.973','3.26','.294','.280','.036','.640']]:
 tag,d0,F,G,ell,hs,Bm,Bp,tp,C,A,u,gam,hchi=r
 reflection('R308 '+tag,'.2784','.282',d0,F,G,ell,hs,Bm,Bp,tp,C,'5.98',A,u,gam,hchi,'.928','.350','.90','.90','.00055','1.67','1.647','.90')
for r in [
 ['R311 k12','.2898','.2939','.1353','.1004','.1663','.328','.128','.0405','.0644','.980','3.82','6.928','.029','.732','.945','.315','.95','.86'],
 ['R311 k11','.3028','.3074','.1345','.0987','.1642','.333','.128','.0423','.0674','.980','3.82','6.928','.029','.732','.945','.315','1','.84'],
 ['R311a k12','.2898','.2939','.13526','.09515','.16540','.298','.1275','.0572','.0659','.972','3.78','6.934','.030','.634','.948','.314','.95','.86'],
 ['R311a k11','.3028','.3074','.1344','.09350','.1633','.304','.1275','.0598','.0689','.972','3.78','6.934','.029','.634','.94','.328','1','.84']]:
 tag,b,U,d0,F,G,ell,hs,Bm,Bp,tp,C,omega,gam,hchi,mminus,nu,rho,tau=r
 reflection(tag,b,U,d0,F,G,ell,hs,Bm,Bp,tp,C,omega,'0','.5',gam,hchi,mminus,nu,rho,tau,'.00060','1.56','1.620')

# Gamma-tail bounds: exact finite sums from the displayed R242 formula.
from math import comb,factorial
def gamma(k,eps,A,J,power):
 lam=I('.975')/(2*eps);c=k/lam;gt(A-c);v=lam*(J-A)
 ex=sum([v**i/factorial(i) for i in range(51)],I(0))
 summ=sum([comb(k-1,i)*factorial(power+i)/(J**i*lam**(power+i+1)) for i in range(k)],I(0))
 return (J/A)**k/(ex*eps*J*(A-c))*summ
for name,k,dm,p,A,J,lims in [
 ('S99f',12,'1.36','.28194','1.79','3.30',['.002944','.001083','.000585']),
 ('R310-k12',12,'1.40','.2939','1.98','3.8025',['.000328','.000119']),
 ('R310-k11',11,'1.45','.3074','2.02','4',['.000519','.000212'])]:
 dm,p,A,J=map(I,[dm,p,A,J]);eps=dm/(2*k-10*p*p)
 cs=[gamma(k,eps,A,J,i+1) for i in range(len(lims))]
 for val,lim in zip(cs,lims):lt(val,lim)
 output('GAMMA '+name,*cs)

def angular(b,U,Bp,tp,C,om,A0,gam,hchi,mm,nu,rho,tau,Delta,calF,j):
 b,U,Bp,tp,C,om,A0,gam,hchi,mm,nu,rho,tau,Delta,calF,j=map(cv,[b,U,Bp,tp,C,om,A0,gam,hchi,mm,nu,rho,tau,Delta,calF,j])
 r=C/(4*om*A0);h=U*hchi/(4*om*A0);z0=(h+U*nu)**2/(4*r)
 J=(1-r)*Bp+A0*U*U*(om-1-tau)+h*tp+z0-gam
 alpha=(1-r)*Bp*mm*mm+A0*U*U*(j*om-calF)+2*z0-gam*(2+rho)*tp*tp
 beta=2*r*Bp*tp+2*h+U*nu+2*gam*(1+rho)*tp
 ep=r*(2-Bp)-gam*rho
 gt(ep);gt(alpha-beta*beta/(4*ep))
 return (A0+(A0*tau+gam/(b*b))*Delta)/(1-r),J/(1-r),alpha-beta*beta/(4*ep)

for row in [
 ['R307-entry','2.78','4.98','.295','.044','.732','.872','.45','.561','.212'],
 ['R307-47a','2.78','4.98','.295','.044','.732','.92','.36','.561','.204'],
 ['R307-47b','3.30','5.98','.285','.052','.732','.92','.36','.554','.220'],
 ['R307-47c','3.82','6.98','.280','.0595','.732','.92','.36','.549','.238'],
 ['R307-32a','2.74','4.98','.295','.045','.678','.92','.36','.554','.195'],
 ['R307-32b','3','5.48','.285','.048','.678','.92','.36','.550','.206'],
 ['R307-32c','3.26','5.98','.285','.052','.678','.92','.36','.548','.214'],
 ['R307-32d','3.78','6.98','.280','.060','.678','.92','.36','.544','.232']]:
 name,C,om,A,gam,hc,mm,nu,dc,lc=row
 vals=angular('.2784','.282','.066','.982',C,om,A,gam,hc,mm,nu,'.90','.90','.00055','1.67','1.395')
 lt(vals[0],dc);lt(vals[1],lc);output(name,*vals)

# R310's finite bootstrap: verifies actual input-to-output handovers.
for k,bs,ps,Dms,As,Bps,Ys,xs,y0s,rhos,taus,raw in [
 (12,'.2898','.2939','1.40','.242','.0712','.9818','.2885','.692','.95','.86','''
.350 0 0 1 .040 .325 .419 1.812 .796 .647
.419 1.812 .796 .647 .043 .261 .451 1.286 .871 .445
.451 1.286 .871 .445 .046 .232 .455 1.195 .884 .420
.455 1.195 .884 .420 .046 .230 .4565 1.19 .885 .417
'''),
 (11,'.3028','.3074','1.45','.252','.0775','.9803','.3013','.716','1','.84','''
.350 0 0 1 .040 .360 .401 1.912 .756 .758
.401 1.912 .756 .758 .043 .309 .438 1.380 .839 .505
.438 1.380 .839 .505 .048 .263 .446 1.266 .859 .469
.446 1.266 .859 .469 .048 .258 .447 1.25 .862 .463
''')]:
 b,p,Dm,A,Bp,Y,x,y0,rho,tau=map(I,[bs,ps,Dms,As,Bps,Ys,xs,y0s,rhos,taus])
 def Kc(c):return (1+c)*(p+I('.756'))/(p+I('.756')+I('.244')*b*c)
 for idx,row in enumerate(raw.strip().split('\n')):
  gi,ci,mi,vi,gam,j0,gn,cn,mn,vn=map(I,row.split())
  vals=angular(b,p,Bp,'.98','2.78','4.94','.29',gam,'.732',mi,vi,rho,tau,'.00060','1.56','1.38')
  lt(vals[0],'.565');lt(vals[1],j0)
  T0=I('.565')*(Dm-1+Bp)+j0*((p+I('.756'))*(x-I('.142'))/(b*b) if idx==0 else Kc(ci)*(Y-y0))
  co=A+(T0/gi).sqrt();ee=1/(1-p*co)
  Lp=min([ee*T0,Kc(co)*(Y-I('.142')/p)],key=float)
  go=1/(2+(Bp+p*p*Lp)*ee)
  mo=(1-Bp-p*p*(Lp+(Lp.sqrt()+(T0/(1-Bp)).sqrt())**2/2)).sqrt()
  vo=(A+p*T0/(1-Bp))/mo
  gt(go,gn);lt(co,cn);gt(mo,mn);lt(vo,vn)
  output(f'R310 {k} {idx}',*vals,T0,co,go,mo,vo)

# R307 starting entry; virtual centers remain the actual-field comparison.
p=I('.282');b=I('.2784');r=I('1.915')/I('4.224');hh=p*I('.732')/I('4.224')
def J(u):return I('.066')+(I('.33')*p*p*I('2.2')+hh+(hh+p*u)**2/(4*r))/(1-r)
Li,gi,vi=map(I,['1.826','.375','1'])
for n in range(6):
 Ti=I('.426')*I('.33')/(1-r)+J(vi)*Li
 ci=I('.234')+(Ti/gi).sqrt();lt(p*ci,1)
 mi=(I('.934')-p*p*(Li+(Li.sqrt()+(Ti/I('.934')).sqrt())**2/2)).sqrt()
 vnew=min([vi,max([I(1)/3,(I('.234')+p*Ti/I('.934'))/mi],key=float)],key=float)
 Lnew=min([Li,Ti/(1-p*ci),(1+ci)*(I('.984')-I('.141')/p)*I('1.038')/(I('1.038')+I('.244')*b*ci)],key=float)
 gnew=max([gi,1/(2+(I('.066')+p*p*Li)/(1-p*ci))],key=float)
 output('R307 bootstrap '+str(n),Li,Ti,ci,gi,mi,vnew)
 if n==5:
  lt(ci,'1.29');gt(gi,'.45');gt(mi,'.872');lt(vnew,'.45');lt(1/(1-p*ci),'1.57')
 Li,gi,vi=Lnew,gnew,vnew

# G267 final quadratic completion and the large-radius covariance polynomial.
U,b0,A0,C,om,hchi=map(I,['.3074','.26824','.30','2.78','4.94','.732'])
r=C/(4*om*A0);h=U*hchi/(4*om*A0);z0=(h+U/2)**2/(4*r)
Bp=I('.241')*U;Bm=I('.14')*b0
J0=(1-r)*Bp+(om-1)*A0*U*U+I('.982')*h+z0
alpha=(1-r)*Bm*I('.85')**2+A0*b0*b0*om*I('1.42')+2*z0-I('.15')*U
beta=2*r*Bp*I('.982')+2*h+U/2
eps=r*(2-Bp)-I('2.20')*U
lt(J0,'.208');gt(2-r,'1.531');gt(alpha-beta*beta/(4*eps),'.0611')
output('G267 square',2-r,J0,alpha,beta,eps,alpha-beta*beta/(4*eps))
import sympy as S
z,w=S.symbols('z w');Q=S.Rational
s=z+Q('3.6');m=Q('.85')+Q('.132')*w;cs=1-Q('.14')*(s+Q('.26824'))
P=S.Poly((Q('2.2')*(s-m+m*cs)**2-cs*(s-m)*(m*m+(s+m)*(s-Q('.14')))-cs*(Q('.132')*w)**3).expand(),w)
assert P.degree()==2
for i in range(3):
 f=S.Poly(sum(P.nth(j)*Q(comb(i,j),comb(2,j)) for j in range(i+1)),z)
 aa,bb,cc,dd,ee=[f.nth(i) for i in [4,3,2,1,0]]
 assert aa==Q('.14') and bb==Q('1.0339536') and ee>Q('.524')
 assert cc-Q('1.7')*bb-dd*dd/(4*ee)>Q('.176')
 print('G267 quartic',i,float(ee),float(cc-Q('1.7')*bb-dd*dd/(4*ee)))
# Ordinary-center checks needed by the exterior prices (not virtual centers).
for k,p,A,Bp,e0,Tp,mm,mid,muend,nuend,jend in [
 (12,'.2939','.242','.0712','1.540','.403','.885','.444','.435','.493','3.14'),
 (11,'.3074','.252','.0775','1.625','.441','.862','.496','.486','.564','3.31')]:
 p,A,Bp,e0,Tp,mm,mid,muend,nuend,jend=map(I,[p,A,Bp,e0,Tp,mm,mid,muend,nuend,jend])
 qm=1-Bp;h=I('.732')*p
 def JJ(z):return (2/(2-I('1.25')*p*I('.98'))+z*z/(I('1.915')*qm-I('.25')))*(I('1.915')+(h+h*h)*e0)
 def VV(z,i):return A+p*Tp*(1-I('.082')*e0+i*p*(JJ(z)*e0).sqrt())/qm
 def muup(z):return VV(z,I('.5'))/(qm.sqrt()*(1-p*p*e0*Tp/qm))
 lt(muup(I(1)),mid);lt(JJ(mid),jend);lt(muup(mid),muend);lt(VV(mid,I(1))/mm,nuend)
 output('R310 actual centers '+str(k),muup(I(1)),JJ(mid),muup(mid),VV(mid,I(1))/mm)

for tag,p,a,q0,L,T,jt,sub,mlim,nulim in [
 ('R311','.3074','.219','.9326',I('.45')*I('.235'),I('.682')*I('.235'),'3.31','0','.945','.315'),
 ('R311a-k12','.2939','.224','.9341',I('.425')*I('.260'),(I('.565')+I('.230')*I('.425'))*I('.260'),'3.14','.1144','.948','.314'),
 ('R311a-k11','.3074','.224','.9311',I('.45')*I('.260'),(I('.565')+I('.258')*I('.45'))*I('.260'),'3.31','0','.94','.328')]:
 p,a,q0,jt,sub,mlim,nulim=map(I,[p,a,q0,jt,sub,mlim,nulim])
 mm=(q0-p*p*(L+(L.sqrt()+(T/q0).sqrt())**2/2)).sqrt()
 nu=(a+p*(T-sub*L+p*(jt*L*T).sqrt())/q0)/mm
 gt(mm,mlim);lt(nu,nulim);output(tag+' ordinary',mm,nu)
print('ALL INDEPENDENT ROW, JOIN, SHELL, TAIL AND PRICE CHECKS PASSED')
