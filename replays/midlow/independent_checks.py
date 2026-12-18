"""Independent rational endpoint checks derived from prose; run after original replays."""
from fractions import Fraction as Q
from math import isqrt
import json
def q(x): return Q(str(x))
def lo(x): return Q(isqrt(x.numerator*10**30//x.denominator),10**15)
def hi(x): return lo(x)+Q(1,10**15)
def note(name,**kw): print(json.dumps(dict(name=name,**{k:float(v) for k,v in kw.items()})),flush=True)

# R231: all four whole-line Q minima, two-copy lower bounds and final upper bound.
for k,l,P,A,mu,w,astar,zeta,zeta0 in [(12,'.28985','.29381','.28846','1.40','.75','.261','.047','.042'),(11,'.30281','.30731','.30124','1.45','.78','.271','.051','.047')]:
 l,P,A,mu,w,astar,zeta,zeta0=map(q,[l,P,A,mu,w,astar,zeta,zeta0]);r=q('.435')*l;m=1/(2+l)
 def G(s): return s*(1-P*s)*(1-(s-l)/(2-P))
 h=G(w); delta=q('.630')/((1-l*w)**2*(1-(w-P)/(2-l)))
 assert r<h<m and q('1.65')-w+delta*(G(q('1.65'))-G(w))>q('.48')
 def psi(v):
  t=(v-r)/(m-r)
  return (1-t)**2/r+4*t*(1-t)/(r+m)+t*t/m
 for ac,zc in [(A,zeta0),(astar,zeta)]:
  # Q(v) quadratic, exact minimum over all real v.
  def poly(v):
   U=w+delta*(h-v)
   return r*m*(U-ac)**2-zc*(r+m-v)*(1+U)
  C=poly(0);B=(poly(1)-poly(-1))/2;AA=(poly(1)+poly(-1))/2-C
  minimum=C-B*B/(4*AA); assert AA>q('.042') and minimum>0
  note('R231 Q',k=k,a=ac,zeta=zc,minimum=minimum)
 assert A-q('.586')*zeta0/(P+q('.586'))<astar
 lower=min((w+delta*(h-v)-astar)**2/(P*(psi(v)-q('.20'))) for v in [r,h])
 aa=lo(mu/23);ab=hi(mu/23)
 upper=max(q('.561')*(mu+P*ab-1)+q('.473')*((P+o)*(A-aa)-o*zeta)/l**2 for o in map(q,['.586','.756']))
 upper=max(upper,max(q('.561')*(23*q('.201')**2+P*q('.201')-1)+q('.473')*((P+o)*(A-q('.201'))-o*zeta)/l**2 for o in map(q,['.586','.756'])))
 assert lower>upper
 note('R231 final',k=k,lower=lower,upper=upper,gap=lower-upper)

# T236 normal-feedback rows; verify the quantitative strict contradictions.
for k,l,P,A,a0,d0,eta,rows in [
 (12,'.28985','.29381','.28846','.2569',14,'.904',[('.91','.01242','.278'),('.64','.01080','.265')]),
 (11,'.30281','.30731','.30124','.2656',13,'.895',[('.91','.01569','.306'),('.69','.01370','.292')])]:
 l,P,A,a0,eta=map(q,[l,P,A,a0,eta]);r=q('.465')*l;sg=q('.694')
 def alower(D):return (lo(P*P+4*d0*(1+D))-P)/(2*d0)
 for c,G,v in rows:
  c,G,v=map(q,[c,G,v]);U=(A/r)**2*(1+1/sg)
  alpha=(1-P*c)*(1-P*r)/((1+c)*(1+r));J=l*(1+l)*r*c/((1+c)*(1+r))
  H=eta*alpha-J*U;Y=alpha-J+l/q('.756')-H;X=P*(1+P/q('.586'))
  beta=q('.561')*P*P/(eta*(1-P*c));gamma=q('.368')/(eta*(1-P*c))-(1-eta)/eta
  derivative=Y*beta/gamma-J-X/(2*d0*a0+P)
  gap=H*G+J*G/beta-X*(A-alower(G/beta))
  assert H>0 and Y>0 and derivative>q('.022') and gap>0
  fv=(hi(4*v*(1-v)+P*P*v*v)+P*v)/2
  E=l*(v-A*fv)**2/(fv*(1-a0*fv)); assert E>G
  note('T236 feedback',k=k,c=c,derivative=derivative,gap=gap,E_minus_G=E-G)

# Centering allowances, with corrected k2 floor for the fourth effective rank.
for name,v,kmin,DB in [('B242','.211','1.96','.242'),('B245','.213','1.959','.245')]:
 v,kmin,DB=map(q,[v,kmin,DB]);kmax=q('2.024');J=q('.11275')*kmax+q('.054')*v
 ratio=Q(8,3)*q('.85')*J*J/kmax
 Jmin=q('.11275')*kmin+q('.054')*v
 first=q('.85')*(kmax/32)**2+q('.16')*q('1.092')**2/4
 assert first<q('.85')*Jmin*Jmin/q('.75') and q('.85')*Jmin>q('.16')*q('1.092')
 assert ratio<q('.065') and ratio*DB<q('.016')
 note('centering '+name,ratio=ratio,debit=ratio*DB)
assert 2-q('.426')*q('.30731')**2>q('1.959')

# B245 branch and support seams are literal exact inclusions.
assert q('.084')<q('.08428')<q('.125')<q('.140')
assert q('.35')**2-q('1.195')>q('-1.08')
assert q('1.195')-q('.28')<q('.96')**2
assert q('1.195')+q('1.50')<q('1.65')**2
assert (Q(2,3)**3)*q('1.50')**4==q('1.50')
for k,l,P,a0,Ac,Lam,sg,G,v,X0,cc in [
 (12,'.28985','.29381','.2592','.2644','.00426','.69325','.01123','.252','1.937','.098'),
 (11,'.30281','.30731','.2678','.2729','.00503','.694','.01244','.264','1.919','.107')]:
 l,P,a0,Ac,Lam,sg,G,v,X0,cc=map(q,[l,P,a0,Ac,Lam,sg,G,v,X0,cc]);w=q('.59');s0=q('.87');r=q('.47')*l
 assert P*P*q('.746')*q('.125')/(q('.91')*(1-P*q('.72')))<G
 fv=(hi(4*v*(1-v)+P*P*v*v)+P*v)/2
 fl=(lo(4*v*(1-v)+P*P*v*v)+P*v)/2
 E=l*(v-Ac*fv)**2/(fv*(1-a0*fv));assert E>G
 C0=max(r/(1-v+l*r)+G/(r*sg),fv/(1-v+l*fv)+G/(fl*sg));assert C0<w
 assert 1-(1-l/w)*v>s0
 gap=1+sg-P*P*G/(sg*sg*s0);assert gap>q('1.690')
 h=q('1.351');t=h*h;term=Q(1);f0=term
 for j in range(1,11):term*=t/(2*j+1);f0+=term
 f0+=2*term*t/23
 half=v*(1+(t-l/w)*f0)+3*P*P*(f0-1)**2/(16*t); assert half<1
 ws=G/(2*(1-Lam/2)*(1-hi(w*P/(2-Lam)))**2)
 qq=(Lam/2)/(1+Lam/2);zeta=hi(2*qq+qq*qq)-qq
 norm=((1+2*zeta)*X0*X0+ws/(a0*a0))/s0;assert norm<q('2.25')**2
 hp=X0/(lo(1-v+l*l*v/4)+l*lo(v)/2);hm=q('.525')/(1+P*Ac*q('.525'))
 AA=q('1.30')**2-hp*hm;delta=q('1.30')-(hp+hm)/2;tp=P*Ac
 assert AA>0 and AA*tp-2*delta>0
 shifted=(AA+(AA*tp-2*delta)*q('1.83'))/s0*(1+cc*cc/(s0*AA*a0*a0))
 assert shifted<q('.990')**2
 note('T238 matrix',k=k,E_minus_G=E-G,C0=C0,gap=gap,half=half,norm_squared=norm,shifted_squared=shifted)
for k,l,c,eps,de,ell,Dlo,ls,Dm,Glo in [
 (12,'.28985','.27685','.1195','.223','.394','.1086','.382','.148','.08428'),
 (11,'.30281','.28806','.1239','.251','.426','.1115','.410','.159','.08682')]:
 l,c,eps,de,ell,Dlo,ls,Dm,Glo=map(q,[l,c,eps,de,ell,Dlo,ls,Dm,Glo])
 def alpha_up(D,d):return (hi(l*l+4*d*(1+D))-l)/(2*d)
 gap=c-(eps+de*ell)*Dlo-alpha_up(Dlo,k+4);assert gap>0
 end=(c-alpha_up(Dm,k+4)-eps*Dm)/de;assert end>0
 derivative=-(1/hi(l*l+4*(k+4)*(1+Dm))+eps)/de
 slope=-ls*Dlo/(Dm-Dlo);assert derivative<slope
 lowergap=c-(eps+de*ell)*Glo-alpha_up(Glo,k+3);assert lowergap>0
 note('R232/G285 excess support',k=k,Dlo_gap=gap,endpoint=end,derivative=derivative,slope=slope,G285_gap=lowergap)
print('Independent endpoint and seam checks PASS')
