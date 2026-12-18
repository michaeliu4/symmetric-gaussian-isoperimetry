"""S98zzo's initial and three bootstrap rows, exact rationals and outward roots."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
R=lambda x:F(str(x))
def root(x,upper=True):
 assert x>=0
 d=10**18;n=isqrt(x.numerator*d*d//x.denominator)
 return F(n+int(upper),d)
out={}
for ps,ts,cs in [('.26','1.105','1.96'),('.38','1.36','2.48')]:
 p,T,c=map(R,[ps,ts,cs]);A=p*(p+R('.756'))
 rhs_sq=R('.62')*(1-R('.75')*p*p)*T+A*(R('2.08')*T+R('.9375'))/2
 left=T-A/4;assert left>0 and left*left>rhs_sq
 alt=T-root(R('.31')*T)-p*root(R('.25')*(R('2.08')*T+R('.9375')))-R('.25')*p*p
 assert alt>0
 q=1-p*p-R('.378')*p;g=q/(3-q);assert p+root(T/g)<c
 out[ps]={'root_gap':float(left*left-rhs_sq),'alternate_gap':float(alt),'M_floor':float(g),'c_bound':float(p+root(T/g))}
p=R('.26');r=1-p*p;A=R('2.09')*(1+p/R('.586'));w=R('3.2');c0=R('2.198');d0=R('1.8675')
rows=[('1.96','1','.995','.43','.21','.684','1.505','.587'),('1.51','.59','.746','.40','.186','.600','1.404','.524'),('1.41','.525','.684','.39','.179','.580','1.381','.511')]
vals=[]
for idx,row in enumerate(rows):
 c,mu,alpha,x,U,T,ccap,mucap=map(R,row);h=R('.90') if idx==2 else R('1');l=1/((1-p**4)*(1-p*c));m0=(1+c)/(1-p**4)
 C=c0/(4*x*w);F0=p*h/(4*x*w);D=F0+p*mu+d0*p*x*(1-alpha)/A
 J=p*p*(1-(1+x)*U+2*x*w/(2-R('1.25')*p))+F0-d0*x*(alpha/m0+R('.441')*(1-alpha)/A)
 g=1-C+d0*x*(1-alpha)/A-l*max(F(0),J+D*D/(4*C*r))
 gap=g*T-R('.94355')*x;assert gap>0
 assert (1-p*p/(4*R('.441')*r))/A*T>U
 q=1-p*p*(1+(1-1/m0)*l*T);g0=1/(2+(1-q)/(1-p*c));cnext=p+root(T/g0);assert cnext<ccap
 N=(R('4')/3+p*l+3*p*p*l/(16*r))*T/(2-R('1.25')*p)
 v=(root(l)+1/root(r,False))**2*T/2
 Y=1+(1-(1-p/(7*r))/A)*T
 # denominator decreases with Q for Q>.25, so use q and an upper sqrt(q).
 den=2*q-root(q);assert den>0
 wn=(Y+p*root(N*v/q))/den
 mun=p*wn;assert mun<mucap
 vals.append({'row':idx+1,'g':float(g),'gap':float(gap),'c_next':float(cnext),'mu_next':float(mun)})
out['rows']=vals
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2));print('ALL RATIONAL ASSERTIONS PASSED')
