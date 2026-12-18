"""Directed interval reconstruction of the five S23 contractions; no float sign tests."""
from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));rt=iv.sqrt
B=q('.22');K=q('1.013')
def hi(name,x,y):
 y=q(y);assert x.b<y.a,(name,x,y)
 print(name,'margin',float((y-x).a))
def lo(name,x,y):hi(name,-x,-q(y))
def imax(a,b):return a if a.a>b.b else b if b.a>a.b else iv.mpf([max(a.a,b.a),max(a.b,b.b)])
rows=[
 ['A','.480',None,'1.13','1.40','.063','.308','.162','1.61','1.065','.982','.923','2.49','.637'],
 ['B','.486','.93','.895','1.063','.052','.226','.206','1.23','.921','.750','.703','1.63','.552'],
 ['C','.488','.66','.708','.805','.052','.155','.289','1.01','.828','.614','.579','1.38','.481'],
 ['D','.490','.51','.608','.683','.052','.123','.340','.92','.785','.560','.531','1.26','.442'],
 ['E','.490','.44','.562','.627','.052','.108','.367','.89','.771','.539','.511','1.22','.427']]
D0=q(1);gam0=k0=lam0=ell0=None
for row in rows:
 name=row[0];g=q(row[1]);om=q(row[2]) if row[2] else None
 rho,w,zet,u,ell,gp,tp,lp,hp,kp,dp=map(q,row[3:]);C=q('.1771') if name in ['A','B','C'] else q('.173')
 L=q('1.12') if name=='A' else lam0*D0
 lo(name+' g-floor',1-(2+B*B*(2+L))*g+3*B*B*g*g,0)
 if name=='A':K1=q('2.273')
 else:
  e=B*B*k0;cc=D0*e;rr=gam0-g+(2-g)*e
  lo(name+' translated',2*(g-e)*om+(g+ell0*gam0)*om*om-rr,0)
  lo(name+' top-cubic',(rho-g*B)*(rho-B*(1+om))**2-(1+rho*rho-q('.18')*rho)*B*(1-g)*om*om/(1-cc),0)
  K1=(1+rho*rho-q('.18')*rho)/(1-cc)
  hi(name+' W',imax(g*B+cc/(g*B),rho+cc/rho)/(1-cc),row[4])
  hi(name+' u',B*(w+g*B-w*g/gam0*(1-e/(g*g*(1-cc)))),row[6])
 A=(1-C*q('.8')/2)*(1-u-zet);H=(1-C*q('.8')/2)*(1-u)-C/q('1.6')
 z1=4*A/(3*A+rt(9*A*A+8*A*(H-A)))
 z2=2*A/(2*A+H+rt((2*A+H)**2+4*A*(H-A)))
 f=lambda z:2*z*(1-z)/(A+(H-A)*z)**2
 hi(name+' gamma',1/(2*A*H),row[8]);hi(name+' lambda',z1*f(z1),row[10]);hi(name+' gamma-lambda',(1-z2)*f(z2),row[11])
 hi(name+' t',rt(gp/2)*(1+C*rt(tp)+C*C*tp/8),row[9])
 c1=B*B*D0*hp/q('.30')
 price=B*rt(lp/2)*(1+K1*K1*K**q('2.5')*rho*rt(c1)/2)
 c2=(1-B*B*lp/2)/8-K1/16*(2*rt(K*B*B*lp/2)+rt(B*gp*K*rho))**2
 coeff=q('.30')*(q('.963')+2*(A-H));c=q('1.15')-2*H
 if c.a>=0:constant=q('.5')+c*gp-q('.30')*c2
 else:
  assert c.b<0
  constant=q('.5')+c*g-q('.30')*c2;coeff+=c*(2-g)*B*B
 root=(q('.30')*price+rt((q('.30')*price)**2+4*coeff*constant))/(2*coeff)
 hi(name+' k',root*root,row[12])
 ws= q('1.58') if (B+rt(tp*D0/q('.469'))).a>q('1.58').b else B+rt(tp*D0/q('.469'))
 p1=(1-u-zet)/(1+q('1.15')*ws)
 p2=(1-u-zet/2)**2/(1+q('1.15')*u/B+imax(q(0),q('1.15')*B*hp*D0/q('.479')-u))
 z0=q(0) if name in ['A','B'] else q('.08')
 if name not in ['A','B']:lo(name+' z-floor',H*H*(g-(2-g)*B*B*kp)/2,'.08')
 lo(name+' exterior',(imax(p1,p2)+B*z0/q('.586'))/(1+B/q('.586')),row[7])
 ep=B*B*kp;rp=gp-g+(2-g)*ep
 if name=='A':size=(1-g)/(g+ell*(g-(2-g)*ep)+2*(g-ep)*rt(ell))
 else:
  lo(name+' monotonic-size',(g-ep)**2-ell*rp*rp,0)
  size=(1-g)*rp/((g-ep)**2+(g+ell*gp)*rp)
 hi(name+' D',size,row[13])
 D0,gam0,k0,lam0,ell0=dp,gp,kp,lp,ell
print('S23 five contractions verified for displayed formulas, including output normal price and support loss.')
