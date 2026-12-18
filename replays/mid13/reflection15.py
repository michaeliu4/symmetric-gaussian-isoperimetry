"""Independent exact R302/R303 gamma tails and affine reflection."""
from fractions import Fraction as Q
from math import isqrt,comb,factorial
def q(x):return Q(str(x))
def rt(x,up=False):
 d=10**30;return Q(isqrt(x.numerator*d*d//x.denominator)+int(up),d)
l,P,g=q('.2591'),q('.262'),q('.466')
eps=q('1.30')/(28-q('.687'));lam=q('.975')/(2*eps);k=14;A=q('1.74');J=q('3.04');c=k/lam
assert eps>q('.212')**2 and A>c
e=lam*(J-A);ex=sum(e**i/factorial(i) for i in range(51))
cs=[]
for power,cap in zip([1,2,3],map(q,['.00193','.000594','.000269'])):
 z=(J/A)**k/(ex*eps*J*(A-c))*sum(Q(comb(k-1,i)*factorial(power+i))/(J**i*lam**(power+i+1)) for i in range(k))
 print('R302 gamma',power,float(z));assert z<cap;cs.append(cap)
c1,c2,c3=cs
mu,zeta,kappa=map(q,['.3898','.380','.514']);AA=1+mu*(1-zeta);tt=1-kappa
z0=2*AA*mu*zeta-mu**2*(2*(1-2*zeta+kappa)**2+kappa*kappa*J)
z1=-4*mu*mu*(1-2*zeta+kappa)*(2*zeta-kappa)
z2=mu*mu*(zeta*zeta+kappa*kappa-2*(2*zeta-kappa)**2)
assert z2>q('.04369') and z1*z1-4*z0*z2<q('-.0000575')
for name,r,a,amin,ct,cn,disp,caps in [('R302','.394','.212','.14','.73','.705','42',['.009154','.000139','.02640','.16973','.17805','.13467','.3977']),('R303','.380','.210','.143','.745','.700','105',['.02289','.000343','.02620','.16665','.17763','.13375','.3847'])]:
 r,a,amin,ct,cn,disp=map(q,[r,a,amin,ct,cn,disp]);caps=list(map(q,caps));D=1+r;tau=ct*P;tn=cn*P;B=a*P
 assert 1+1/(g*l*l*(q('.857') if name=='R302' else q('.32')))+3*(q('.82')/g)**2*r<disp
 E1=disp*mu*mu*kappa*kappa*(J*J*c1+2*J*c2+c3)/4
 E2=disp*mu*mu*kappa*kappa*tn*P*P*(J*c1+c2)
 m=mu*mu*tn/2*((1-zeta)**2+kappa*kappa*J+zeta*zeta*(1-zeta)**2/(kappa*kappa-zeta*zeta))+mu*(kappa-zeta)*P*(q('.86')-amin)-AA*mu*zeta*q('.036')
 DW=tt*(tn*D+q('.025')*r)+kappa*B*D
 vals=[]
 for Ga,X in [(q(0),q(0)),(tn*D,q(0)),(tn*D,tn*D)]:
  Y=tau*(D-Ga);V=q('1.018')*(D-Ga)/g
  U1=(4*tt*kappa*a)**2*(Ga-X)+4*kappa**4*a**4*V
  U2=q('2.5')*Y+P*P*X/4
  QW=tt*tt*(q('1.5')*Y+X)+2*tt*kappa*B*X+2*kappa*kappa*a*a*(Ga-X)+(U1/q('.093')+q('.093')*U2)/2
  vals.append(QW)
 QW=max(vals);cost=(mu*DW+m+rt(mu*mu*QW+2*mu*m*DW+m*m,True))/2
 lower=AA*AA-1-E1-E2-cost
 assert E1<caps[0] and E2<caps[1] and m<caps[2] and DW<caps[3] and QW<caps[4] and cost<caps[5] and lower>caps[6]>r
 print(name,'tails/m/DW/QW/cost/lower',*[float(x) for x in [E1,E2,m,DW,QW,cost,lower]],'vertices',list(map(float,vals)))

# R195 cancellations used by T217/T218. The named cost inputs belong to
# the actual moving K; their geometric derivation is owned by mid_low.
for name,C2,Co,Ct,u,ii,xi,v,mucap,capVA,capL in [('T217','4.05','1.65','.42','.44','.17','.164','.20','.51','1.019','6.112'),('T218','3.78','.94','.36','.40','.18','.11','.20','.40','.982','4.941')]:
 C2,Co,Ct,u,ii,xi,v,mucap,capVA,capL=map(q,[C2,Co,Ct,u,ii,xi,v,mucap,capVA,capL])
 U0=1+u;cc=2*(1+xi)/q('1.6725');bbp=q('.057');bbm=q('.04');dj=q('1.90');h=q('.214')
 lam=(U0+q('1.915')*cc*(U0+ii))/(1-q('1.915')*cc*P*P/(4*v))
 J0=U0+ii+lam*P*P/(4*v);J1=cc*J0
 alpha=lam/(4*(q('3.2')*J1-2*U0))
 assert q('1.915')*J1==lam-U0 and 2*U0+lam/(4*alpha)==q('3.2')*J1
 Xc=(lam-U0)*(1-bbp/2)-J0*(1+1/xi)*mucap*mucap
 PL=(C2+Co/u+2*P*Ct+Ct*Ct/ii-U0*bbm+lam*(v+bbp)-(lam-U0)*bbm/2+h*J1+((lam-U0)*bbp+h*J1)**2/(4*Xc))/dj
 assert 2-U0*bbp>dj and Xc>0 and lam*alpha/dj<capVA and PL<capL
 print('R195',name,'lambda/Xc/VA/L',*[float(x) for x in [lam,Xc,lam*alpha/dj,PL]])
