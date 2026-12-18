# Rigorously certify the quarter-pressure T175 mean (rational polynomial Bernstein signs).
from sympy.polys.rings import ring
from sympy import QQ,Rational as R
from math import comb,lcm
from functools import cache
import numpy as np
rg,bb,yy,ll=ring("beta Y ell",QQ)
b=R('.22')+R('.026')*bb
b2=b*b
P=R('.25'); omega=P/R('4.48'); q0=R('1.12')*2*P*P/(2-R('1.25')*P)
M=R('1.03')
C,A,J,F,I,D=map(R,['.5204','.308752','-.269145','.281272','.353827','3.545588'])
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
cuts=['.50','.665','.74','.78','.805','.84','.87','.90','.935','1']
for k in range(len(cuts)-1):
 y0=R(cuts[k]); y1=R(cuts[k+1]) if k<len(cuts)-2 else 1-R('.217')*b2
 y=y0+(y1-y0)*yy
 B=b2*y;delta=1-B/2;c=R('1.025')-B
 L=(R('.34128') if k<=2 else R('1.586')*(1-y-R('.217')*b2))*ll
 Q=1-B-b2*L
 VA=((2*y-1)*(1-B)-b2*(1-y)*L if k==0 else ([R('1.33'),R('1.33'),R('1.325')-R('.28')*(y-R('.78')),R('1.315')-R('.49')*(y-R('.805')),R('1.291')-R('.95')*(y-R('.84')),R('1.256')-R('1.35')*(y-R('.87')),R('1.207')-R('1.8')*(y-R('.90')),R('1.105')-R('2.95')*(y-R('.95'))][k-1])-1+B-b2*L)
 As=[(C,A,J,F,I,D),tuple(map(R,['.51620','.291784','-.225534','.421234','.385150','4.210018'])),tuple(map(R,['.51354','.270509','-.184901','.512230','.464577','5.360911']))]
 C,A,J,F,I,D=As[0] if k<5 else As[1] if k<7 else As[2]
 for case in range(4):
  w=0 if case%2==0 else L/2
  den=Q if case>=2 else rg.one
  mune=R('.923')**3*b*y if case>=2 else R('.396')
  gn=2*omega*den+b*mune
  pn=omega*den+b*mune
  Dbase=C+A*(Q-1)+J*(R('.025')-B)+F*((R('.025')-B)**2+b2*L/2)-I*M*c+D*(Q+M*M*(c*c+b2*w))
  al=I+D*M*(delta*(1+b2*w)-2*(c+b2*w))
  coeff=I+D*M*(B-R('.05')-B*b2*w)
  claim=R(['.512','.51185','.51185','.51185','.5117','.5098','.5098','.5066','.5066'][k])
  z=(Dbase-claim)*den-coeff*gn/4
  KN=D*M*((4*delta*Q-2*b2*(R('.16')*VA+(q0+omega)*L))*den**2-b2*L*pn**2/2-delta*(1+b2*w)*gn**2/4)
  Rneed=-al*KN-z*z
  Fval,denom=bern(Rneed)
  assert Fval.min()>0
  print(k,case,Rneed.degrees(),float(R(Fval.min(),denom)),flush=True)

