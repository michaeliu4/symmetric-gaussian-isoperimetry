"""Independent interval checks for T269, odd-shell constants, and weak-plane joins."""
from interval_core import *
for U,m,xi,s0,eta in [('1.415','.916','.048','.187','.053'),('1.265','.94','.0326','.207','.041')]:
 U,m,xi,s0,eta=map(I,[U,m,xi,s0,eta]);B=I('.25');mu=I('.625');e=((U-1)*s0+B*B)/(1-B*B-U*s0)
 vertex=B*(m*(1-m*m)+(U-m)**2/(4*U));c1=B*(mu*(2+xi/mu-m*(m+s0))**2/(4*(m+s0))+xi);c2=B*(mu*e*(2-m*m)+xi*(1+e))
 assert vertex<xi and c1<eta and c2<eta
 print('T269 pointwise',vertex,c1,c2,'<',eta)
for rho,eta,A,L,C in [('1.72','.053','.0508','.1708','.208'),('1.72','.041','.05442','.17054','.201'),('1','.041','.05988','.16287','.187'),('.8','.041','.06186','.16067','.182'),('.7','.041','.06297','.15954','.1793')]:
 rho,eta,A,L,C=map(I,[rho,eta,A,L,C]);f=I('.24219')**2/(4*L);c2=A-f*I('.7902');c1=f*I('.1163')*(rho/I('.9375')).sqrt();c0=f*(I('.7902')+I('.1163')*rho)
 assert c2<0
 bound=c0-c1*c1/(4*c2)+max(I('.15625')**2/(4*A),(L+eta*rho.sqrt())/2)
 assert bound<C;print('T269 scalar',rho,bound,'<',C)
B=I('.25');ss=I('1.016')
for name,K,rho,c,lam,gam,dmax,pmin in [('R271','1.323','.667','.03125','.60','1','.108','.08355'),('R272','1.115','.463',str(F('.315')*F('.46')/16),'.37','.70','.029','.1058'),('S30','1.136','.485',str(F('.34')*F('.66')/16),'.37','.70','.039','.105')]:
 K,rho,c,lam,gam=map(I,[K,rho,c,lam,gam]);delta=K*K*ss**F(5,2)*rho*c.sqrt()/2
 psi=(1-B*B*lam/2)/8-(K*ss/16)*(2*B*(lam/2).sqrt()+(B*gam*rho).sqrt())**2
 assert delta<I(dmax) and psi>I(pmin);print(name,'delta/Psi',delta,psi)
# Gate to the relaxed exterior entry and final dimension windows.
assert (I('1.443')-I('.67')*I('.22')**2)/(I('.67')*I('.22'))**2<I(65)
assert (I('1.34')-I('.76')*I('.22')**2)/(I('.76')*I('.22'))**2<I(47)
assert I('.951')-I('1.164')*I('.215')>I('.67')
assert I('.951')-I('.891')*I('.207')>I('.76')
assert I('.951')-I('.827')*I('.215')<I('.78')
# V281 H coefficient maximum and V282 common-weight hypotheses.
x=I('.49');z=I('.0484');ratio=(1-I('2.8')*x*z*(1-3*I('.675')**2*I('.0625')))/(2*x-x*x*z)
assert ratio<I('.97');print('V281 H coefficient',ratio)
q=I('1.75')*I('.51')/(I('.827')+I('17.14')/47);assert q<I('.75')
xi=I('.6')+I('1.2')/47; slope=2*(I('1.31')*I('.0625')-I('.31'))+q*I('.0625')*(4+I('6.98')*xi)
assert slope<0;print('V282 H substitution slope',slope)
assert I('.234')*I('1.22')*I('.03125')<I('.009')
assert 1/I('.49')<I('2.041')
print('ALL PRESSURE/MOMENT INTERVAL CHECKS PASSED')
# S28 normal-direction finish and S29 first operator gates.
for n,w,cap in [('.65','1.65','.89'),('.615','1.43','.89'),('.610','1.40','.89')]:
 n,w=map(I,[n,w]);zz=(1-B*w)*n;s0=(zz/(1-n)).sqrt();val=zz*(s0-B)**2/(s0*B);assert val>I(cap);print('normal-direction contradiction',n,w,val)
for n,x in [('.65','1.43'),('.615','1.40'),('.610','1.39')]:
 n,x=map(I,[n,x]);qq=x-1/((1/n-1)*x+I('.22'));val=(I('1.65')-x)*(1-I('.22')*x)-I('.34')*qq-I('.22')*I('.34')/(I('.34')+I('.22')*I('1.24'))*qq*qq
 assert val<-I('.013');print('S29 top W failure',x,val)
# V281 Haar selector with the updated .558 coefficient.
for p in [I('.447'),I(1)]:
 val=(1+p)**2/(2*(1-I('.558')/4))-I('1.20')*(1+p*p)+(1-I('.32')**2)/4
 assert val>I('.00125');print('V281 pair corner',p,val)
for p,qv in [(I('.447'),I('.32')),(I('.447'),I('.447')),(I(1),I('.32')),(I(1),I(1))]:
 val=(1+p+qv)**2/(3*(1-I('.558')*I(2)/5))-I('1.20')*(1+p*p+qv*qv)+(1-qv*qv)/4
 assert val>I('.00155');print('V281 triple corner',p,qv,val)
assert (I('1.326')-I('1.27')*I('.011'))**2/(4*(1-I(1)/64))<I('.44')
print('ALL ADDITIONAL ENTRY AND ROTATION CHECKS PASSED')
# S29 exterior moment constants, independently enclosed.
def laplaceF(c):
 c=I(c);x=c/2
 integ=I(0)
 for j in range(22):integ+=(-1)**j*x**(2*j+1)/(factorial(j)*(2*j+1))
 hi=integ+x**45/(factorial(22)*45)
 # The first sum ends at odd order 21, hence is a lower bound.
 return (c*c/4).exp()*(SQRTPI/2-I(integ.lo,hi.hi))
f0=laplaceF('.25');f1=laplaceF('.75');GG=(1-I('.75')*f1)/2;HH=(f1-I('.75')*GG)/2;TT=f0-f1-I('.5')*GG
ome=(2*TT-I('.25')*HH)/(I('.5')*TT);assert ome>I('.6368');print('S29 exterior lower mean',ome)
p=lambda x: I('.25')*x/(1+I('.25')*x)
assert 6/(2-p(I(8).sqrt()))<I('3.784')
ceiling=I('1.5')/(2-(1-2/I('3.784'))*p(I('3.784').sqrt())).sqrt();assert ceiling<I('1.106');print('S29 exterior upper mean',ceiling)
print('ALL EXTERIOR MOMENT JOINS PASSED')
