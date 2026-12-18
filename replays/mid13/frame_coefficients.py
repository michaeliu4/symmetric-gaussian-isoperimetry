"""Exact T235 specialization of the V202 accretivity polynomial."""
from fractions import Fraction as F
from math import isqrt
def root(x,up=False):
    d=10**30
    return F(isqrt(x.numerator*d*d//x.denominator)+int(up),d)
a0,n0,ss,t0,t1,M,X,m,c,l=map(F,['.255','.240','.882','.07099','.07815','1.813','1.922','.488','.093','.27842'])
assert n0<a0*a0*X*X
assert F('.46226')/a0<M
assert F('1.017')/(2+t1+F('.0041'))>m
hm=m/(1+t1*m)
hp=X/(root(1-n0+l*l*n0/4)+l*root(n0)/2)
assert F('1.2545')-hm<F('.785') and hp-F('1.2545')<F('.785')
Dm=1+t0*m-(1-2*t0*m)*n0;D0=1+t0*m
cN=D0/(2*n0)*(Dm**-2-D0**-2)
k0=(M-m)/(4*(1-n0)*Dm**2)
g1=3*m/(1+t1*m)**2
g2=3*m*(1-2*t1*m)/(1+t1*m)**3
assert g2>k0 and g1-c*X*cN>0
loss=g2*k0*(t1*c*X)**2/(g2-k0)
coefs=[hm-loss,-c/D0,g1*a0*a0,-c*cN*a0*a0,g2*a0**4]
lower=list(map(F,['.46978','-.08989','.08833','-.00763','.00511']))
assert all(z>=zz for z,zz in zip(coefs,lower))
print('Exact lower-polynomial coefficient differences:',*[float(z-zz) for z,zz in zip(coefs,lower)])
print('Pencil endpoints:',float(hm),float(hp),'net directional variance loss:',float(loss))
