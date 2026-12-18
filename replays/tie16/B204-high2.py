# Rigorously certify the quarter-pressure T175 mean (rational polynomial Bernstein signs).
from sympy.polys.rings import ring
from sympy import QQ,Rational as R
from math import comb,lcm
from functools import cache
import numpy as np
rg,bb,yy,ll=ring("beta Y ell",QQ)
b=R('.25083')+R('.00259')*bb
b2=b*b
P=R('.254'); omega=P/R('4.48'); q0=R('1.12')*2*P*P/(2-R('1.25')*P)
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
cuts=list(map(R,['.79','.805','.83','.84','.87']))
caps=list(map(R,['1.298','1.294','1.294','1.291']))
for k in range(len(cuts)-1):
 y0,y1=cuts[k],cuts[k+1]
 y=y0+(y1-y0)*yy
 B=b2*y;delta=1-B/2;c=R('1.025')-B
 Mbar=caps[k] if y0<R('.84') else caps[k]-R('.95')*(y-R('.84'))
 L=R('.7656')*(Mbar-1+B)*ll
 Q=1-B-b2*L
 VA=Mbar-1+B-b2*L
 As=[(C,A,J,F,I,D),tuple(map(R,['.51620','.291784','-.225534','.421234','.385150','4.210018'])),tuple(map(R,['.51354','.270509','-.184901','.512230','.464577','5.360911']))]
 for ix,(C,A,J,F,I,D) in [(1,As[1])]:
  for case in range(4):
   w=0 if case%2==0 else L/2
   den=rg.one
   mune=R('.851971392')*b*y*(1+B) if case>=2 else R('.372')
   gn=2*omega*den+b*mune
   pn=omega*den+b*mune
   Dbase=C+A*(Q-1)+J*(R('.025')-B)+F*((R('.025')-B)**2+b2*L/2)-I*M*c+D*(Q+M*M*(c*c+b2*w))
   al=I+D*M*(delta*(1+b2*w)-2*(c+b2*w))
   coeff=I+D*M*(B-R('.05')-B*b2*w)
   KN=D*M*((4*delta*Q-2*b2*(R('.16')*VA+(q0+omega)*L))*den**2-b2*L*pn**2/2-delta*(1+b2*w)*gn**2/4)
   for claim in map(R,['.511']):
    z=(Dbase-claim)*den-coeff*gn/4
    Rneed=-al*KN-z*z
    Fval,denom=bern(Rneed)
    assert Fval.min()>0, (k,case,claim,Fval.min())
    assert max(bern(al)[0].flat)<0, (k,case,'alpha sign')
    print(k,ix,case,str(claim),float(R(Fval.min(),denom)),flush=True)

