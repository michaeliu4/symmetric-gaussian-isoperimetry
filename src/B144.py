# Rigorously certify the optimized .22 mean (rational polynomial Bernstein signs).
from sympy.polys.rings import ring
from sympy import QQ,Rational as R
from math import comb,lcm
from functools import cache
import numpy as np
rg,bb,yy,ll=ring("beta Y ell",QQ)
b=R('.20')+R('.02')*bb
b2=b*b
P=R('.22'); omega=P/R('4.48'); q0=R('1.12')*2*P*P/(2-R('1.25')*P)
M=R('1.03')
C,A,J,F,I,D=map(R,['.518730','.321117','-.299278','.302339','.336256','3.628307'])
@cache
def powto(n):
 S=lcm(*(comb(n,k) for k in range(n+1)))
 return np.array([[comb(j,k)*(S//comb(n,k)) if k<=j else 0 for k in range(n+1)] for j in range(n+1)],dtype=object), S
def bern(p):
 coeff,part=p.clear_denoms()
 a=np.zeros(tuple(i+1 for i in p.degrees()),dtype=object)
 for k,v in part.items():a[k]=int(v)
 sc=int(coeff)
 for i,u in enumerate(a.shape):
  B,D=powto(u-1);sc*=D
  a=np.moveaxis(np.tensordot(B,a,axes=(1,i)),0,i)
 return a,sc
cuts=['.50','.668','.684','.765','.802','.870','.924','.962','1']
for k in range(len(cuts)-1):
 y0=R(cuts[k]); y1=R(cuts[k+1]) if k<len(cuts)-2 else 1-R('.118')*b2
 y=y0+(y1-y0)*yy
 B=b2*y;delta=1-B/2;c=R('1.025')-B
 L=(R('.4106') if k<=2 else R('1.787')*(1-y-R('.118')*b2))*ll
 Q=1-B-b2*L
 VA=2*y-1 if k==0 else ([R('1.330'),R('1.330'),R('1.330'),R('1.289')-R('.85')*(y-R('.85')),R('1.217')-R('1.83')*(y-R('.90')),R('1.104')-R('2.66')*(y-R('.95')),R('1.015')-R('3.18')*(y-R('.98'))][k-1])-1+B-b2*L
 for case in range(4):
  w=0 if case%2==0 else L/2
  den=Q if case>=2 else rg.one
  mune=R('.951')**3*b*y if case>=2 else R('.314')
  gn=2*omega*den+b*mune
  pn=omega*den+b*mune
  Dbase=C+A*(Q-1)+J*(R('.025')-B)+F*((R('.025')-B)**2+b2*L/2)-I*M*c+D*(Q+M*M*(c*c+b2*w))
  al=I+D*M*(delta*(1+b2*w)-2*(c+b2*w))
  coeff=I+D*M*(B-R('.05')-B*b2*w)
  claim=R(['.5090','.5092','.50925','.50925','.5088','.5080','.5068','.5056'][k])
  z=(Dbase-claim)*den-coeff*gn/4
  KN=D*M*((4*delta*Q-2*b2*(R('.16')*VA+(q0+omega)*L))*den**2-b2*L*pn**2/2-delta*(1+b2*w)*gn**2/4)
  Rneed=-al*KN-z*z
  Fval,denom=bern(Rneed)
  assert Fval.min()>0
  print(k,case,Rneed.degrees(),float(R(Fval.min(),denom)),flush=True)

