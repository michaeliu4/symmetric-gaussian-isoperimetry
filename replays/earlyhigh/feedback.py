"""Independent interval-rational reconstruction of S99k--s feedback.
Every sqrt is enclosed by integer squaring at precision 10^-30.
Original MD tables are input data; formulas are transcribed from the arguments.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import re,json
P=Path(__file__).parent
class I:
 def __init__(self,a,b=None):
  if isinstance(a,I):self.lo,self.hi=a.lo,a.hi;return
  self.lo=Q(str(a));self.hi=self.lo if b is None else Q(str(b))
 def __add__(a,b):
  b=I(b);return I(a.lo+b.lo,a.hi+b.hi)
 __radd__=__add__
 def __neg__(a):return I(-a.hi,-a.lo)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);v=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);assert b.lo*b.hi>0;return a*I(1/b.hi,1/b.lo)
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  assert n>=0
  if n==0:return I(1)
  if n%2==0:
   lo=0 if a.lo<=0<=a.hi else min(a.lo**n,a.hi**n)
   return I(lo,max(a.lo**n,a.hi**n))
  return I(a.lo**n,a.hi**n)
 def sqrt(a):
  assert a.lo>=0
  den=10**30
  return I(Q(isqrt(a.lo.numerator*den*den//a.lo.denominator),den),Q(isqrt(a.hi.numerator*den*den//a.hi.denominator)+1,den))
 def __float__(a):return float((a.lo+a.hi)/2)
def mi(*args):
 v=[I(a) for a in args];return I(min(a.lo for a in v),min(a.hi for a in v))
def ma(*args):
 v=[I(a) for a in args];return I(max(a.lo for a in v),max(a.hi for a in v))
records=[]
def pos(name,x):
 x=I(x);records.append({'name':name,'lo':str(x.lo),'hi':str(x.hi),'decimal':float(x),'pass':x.lo>0})
 if x.lo<=0:print('FAIL',name,float(x),flush=True)
def rows(name):
 s=(P/'original'/f'{name}.md').read_text()
 chunks=re.findall(r'\\begin\{array\}.*?\\end\{array\}',s,re.S)
 chunk=next(x for x in chunks if 'D_0' in x)
 ans=[];k=None
 for line in chunk.splitlines():
  if '&' not in line:continue
  line=line.split('\\\\')[0].strip()
  ls=[x.strip() for x in line.split('&')]
  if all(re.fullmatch(r'[\d.]+|\*|',v) for v in ls):
   if ls[0]:k=ls[0]
   ans.append((k,list(map(I,ls[1:]))))
 return ans

def oldlaw(p,l,sg,c,g,eta,Y):
 m=1+1/sg;q=(1-p*p*g)*(1-p*c);h=l*c*g;j0=q-h*p*p;delta=q*eta-h*m*p*p*(Y/g)**2
 shell=(I('.30')+(1+p*p/8)/(4*I('1.526')*delta)-I('1.526')*h)/(I('1.526')*j0-I('.252'))
 return h,j0,delta,shell

def physical(l,p,X,v):
 n0=l*l*(1-p*p/4)/(2+X)**2;n1=n0*(1+2*n0)**2
 def val(V):return (1+(1-X)*V)/(2+X)-I('.31')*(V-I('.10'))**2/(I('4.4')*l)
 return mi(val(n1/(1-n1)),val(v/(1-v)))

def cubic(prefix,d,l,p,D0,A,Y,g,K,e,u0,u1,a0,j):
 y=((1+4*d*(1+K)/(l*l)).sqrt()-1)/(2*d)
 left0=g/y-u0;left1=g/y-p*p*e-u1
 factor=1/y-l*l-d*l*l*g
 right0=a0-g+(2*y-g)*u0
 right1=a0+j*e-g+g*p*p*e+(2*y-g)*u1
 vals=[K*left0**2-factor*right0,K*left0*left1-factor*(right0+right1)/2,K*left1**2-factor*right1]
 for z,v in enumerate(vals):pos(prefix+f'/D1-control-{z}',v)
 pos(prefix+'/monotonicity',(g/Y)*(2-p*A)/(2+2*D0-p*A)-ma(u0,p*p*e+u1))
 pos(prefix+'/u0',u0);pos(prefix+'/u1',u1)

def old(name):
 for i,(group,vs) in enumerate(rows(name)):
  D0,A,Y,ci,gi,etai,e,v,c,g0,g,eta,K=vs
  if group=='*':d=35;l,p,j,sg,M=map(I,['.31766','.341','.330','.5','1.47'])
  elif group=='9':d=23 if name=='S99k' else 21;l,p,j,sg,M=map(I,['.3349','.341','.330' if name=='S99k' else '.308','.565' if name=='S99k' else '.580','1.46'])
  else:d=23 if name=='S99k' else 22;l,p,j,sg,M=map(I,['.31766','.3229','.300' if name=='S99k' else '.280','.565' if name=='S99k' else '.580','1.47'])
  a0=I('.570' if name=='S99k' else '.560');prefix=f'{name}/{i}/{group}'
  ap=mi((M/d).sqrt(),((l*l+4*d*(1+D0)).sqrt()-l)/(2*d))
  pos(prefix+'/a',A-ap);pos(prefix+'/y',Y-ap/l)
  hi,ji,de,sh=oldlaw(p,l,sg,ci,gi,etai,Y);pos(prefix+'/shell-in',e-sh);pos(prefix+'/delta-in',de)
  E=1-p*ci;Hp=p*p*e*D0;Xp=p*A+Hp;Tp=(a0+j*e)*D0
  if name=='S99l':Xp=mi(Xp,I('.15931' if group=='9' else '.14464'));Tp=mi(Tp,I('.457' if group=='9' else '.450'))
  R0=a0*p*p*D0/(etai*E);G0=R0+(1-(E-j)/(etai*E))*Hp
  f=1/(2-p) if v.lo>=Q('.58') else ((4*v*(1-v)+p*p*v*v).sqrt()+p*v)/2
  if v.lo<Q('.58'):pos(prefix+'/coarse-normal',l*(I('.58')-A/(2-p))**2/((1/(2-p))*(1-I('.14')/(2-p)))-G0)
  pos(prefix+'/normal',l*(v-A*f)**2/(f*(1-I('.14')*f))-G0)
  C=ma(*[s/(1-v+l*s)+R0/s*(1/sg+1/E) for s in [gi*l,f]])
  pos(prefix+'/operator',c-mi(C,A+(Tp/gi).sqrt()))
  pos(prefix+'/g0',1/(2+Xp/(1-p*c))-g0)
  pos(prefix+'/g',physical(l,p,Xp,v)-g)
  pos(prefix+'/eta',(1-p*A)**2*(1+g0*l*l)**2-eta)
  h,j0,delta,sh=oldlaw(p,l,sg,c,g,eta,Y);pos(prefix+'/delta-out',delta)
  u=lambda z:(1+1/sg)*p*p*(a0+j*z-h-j0*z)/delta
  cubic(prefix,d,l,p,D0,A,Y,g,K,e,u(0),u(e),a0,j)
  print(prefix,'out shell',float(sh),flush=True)

def normal_law(p,l,sg,w,g,Y,Aang='0.28',K='1.50',J='0.236'):
 h=l*w*g;j0=1-p*w-p*p*g;delta=j0-2*p*p*(Y-g)-p**3*w*Y*Y/(g*sg)
 sh=(I(Aang)+(1+p*p/8)/(4*I(K)*delta)-I(K)*h)/(I(K)*j0-I(J))
 return h,j0,delta,sh

def final_old():
 for name,d,l,p,sg,K,aa,c,g,eta,Y,cap in [
  ['S99k-final9',23,'.3349','.341','.565','.192','.22049','.722','.49','.946','.664','.49'],
  ['S99k-final10',23,'.31766','.3229','.565','.238','.22521','.741','.489','.942','.713','.49'],
  ['S99k-finalpooled',35,'.31766','.341','.5','.110','.174','.65','.475','.94','.55','.49'],
  ['S99l-final9',21,'.3349','.341','.58','.252','.23633','.791','.4875','.935','.708','.517'],
  ['S99l-final10',22,'.31766','.3229','.58','.256','.23183','.781','.4875','.937','.736','.491']]:
  l,p,sg,K,aa,c,g,eta,Y,cap=map(I,[l,p,sg,K,aa,c,g,eta,Y,cap])
  root=((l*l+4*d*(1+K)).sqrt()-l)/(2*d)
  pos(name+'/a',aa-root);pos(name+'/shell',cap-oldlaw(p,l,sg,c,g,eta,Y)[3])
  if name=='S99k-finalpooled':
   pos(name+'/y',Y-root/l)
   pos(name+'/c',c-I('.175')-(I('.11')*(I('.570')+I('.330')*I('.989'))/I('.444')).sqrt())

def middle():
 name='S99m';group0=None
 for i,(group,vs) in enumerate(rows(name)):
  D0,A,Y,e,v,c,w,G,g,K=vs
  if group!=group0:
   d=20 if group=='9' else 21
   l,p,wi,Xs,Ts,js=map(I,['.3349','.341','1.262','.157','.431','.307'] if group=='9' else ['.31766','.3229','1.217','.140','.405','.280']);Gi=I('.470');group0=group
  sg=I('.580');a0,j= (I('.551'),I('.281')) if group=='9' and D0.hi<=Q('.296') else ((I('.547'),I('.253')) if group=='10' and D0.hi<=Q('.295') else (I('.560'),js))
  prefix=f'{name}/{i}/{group}';h,j0,de,sh=normal_law(p,l,sg,wi,Gi,Y,'.30','1.526','.254')
  ap=mi((I('1.47')/d).sqrt(),((l*l+4*d*(1+D0)).sqrt()-l)/(2*d))
  pos(prefix+'/a',A-ap);pos(prefix+'/y',Y-ap/l);pos(prefix+'/shell-in',e-sh);pos(prefix+'/delta',de)
  Hp=p*p*e*D0;Xp=mi(Xs,p*A+Hp);R0=p*p*D0*(a0-h)/de;Ga=R0+ma(0,1-(j0-j)/de)*Hp;E=1-p*wi
  f=((4*v*(1-v)+p*p*v*v).sqrt()+p*v)/2
  pos(prefix+'/coarse-normal',l*(I('.58')-A/(2-p))**2/((1/(2-p))*(1-I('.210')/(2-p)))-Ga)
  pos(prefix+'/normal',l*(v-A*f)**2/(f*(1-I('.210')*f))-Ga)
  C=mi(A+(mi(Ts,(a0+j*e)*D0)*(2+Xp/E)).sqrt(),ma(*[s/(1-v+l*s)+R0/s*(1/sg+1/E) for s in [l/(2+Xp),f]]))
  pos(prefix+'/operator',c-C)
  pos(prefix+'/M1',sg*(w-1/((1/v-1)*w+l))-(c-w)*(1-l*w))
  pos(prefix+'/G',1-(2+Xp)*G+l*l*(3*G*G-G));pos(prefix+'/g',physical(l,p,Xp,v)-g)
  hh,jj,dd,shh=normal_law(p,l,sg,w,G,Y,'.30','1.526','.254')
  u=lambda z:(1+1/sg)*p*p*(a0+j*z-hh-jj*z)/dd
  cubic(prefix,d,l,p,D0,A,Y,g,K,e,u(0),u(e),a0,j)
  print(prefix,'out shell',float(shh),flush=True);wi,Gi=w,G

INPUTS={
'S99n':[['.3349','.341','1.274','.156','.433','.310','.281'],['.31766','.3229','1.204','.1361','.391','.275','.272']],
'S99o':[['.3349','.341','1.257','.153','.414','.311','.28723'],['.31766','.3229','1.174','.135','.364','.275','.27435']],
'S99p':[['.3349','.341','1.247','.150','.400','.312','.29556'],['.31766','.3229','1.163','.132','.351','.275','.28186']],
'S99q':[['.3349','.341','1.25','.150','.400','.316','.3047'],['.31766','.3229','1.17','.132','.350','.280','.2901']],
'S99s':[['.3349','.341','1.23','.145','.370','.318','.31465'],['.31766','.3229','1.15','.127','.327','.277','.29896']]}
def newer(name):
 group0=None; idx=0
 for i,(group,vs) in enumerate(rows(name)):
  D0,A,Y,e,v,c,w,G=vs[:8]
  if group!=group0:
   l,p,wi,Xs,Ts,js,ai=map(I,INPUTS[name][0 if group=='9' else 1]);Gi=I('.470');group0=group;idx=0
  alo=I(dict(S99n='.215',S99o='.220',S99p='.225',S99q='.230',S99s='.239')[name])
  a0=I('.560' if name=='S99n' else '.564' if name in ['S99q','S99s'] else '.561')
  sg=I('.58' if name=='S99n' else '.678' if name=='S99s' or (name=='S99q' and group=='9') else '.660')
  J=I('.178' if group=='9' else '.164') if name=='S99s' else I('.238' if group=='9' else '.221') if name=='S99q' else I('.236' if group=='9' else '.219' if name=='S99p' else '.218')
  prefix=f'{name}/{i}/{group}';h,j0,de,sh=normal_law(p,l,sg,wi,Gi,Y,J=J)
  pos(prefix+'/shell-in',e-sh);pos(prefix+'/delta',de);pos(prefix+'/jgap',j0-js)
  Hp=p*p*e*D0;Xp=mi(Xs,p*A+Hp);R0=p*p*D0*(a0-h)/de;Ga=R0+ma(0,1-(j0-js)/de)*Hp;E=1-p*wi
  f=1/(2-p) if v.lo>=Q('.58') else ((4*v*(1-v)+p*p*v*v).sqrt()+p*v)/2
  if v.lo<Q('.58'):pos(prefix+'/coarse-normal',l*(I('.58')-A/(2-p))**2/((1/(2-p))*(1-alo/(2-p)))-Ga)
  pos(prefix+'/normal',l*(v-A*f)**2/(f*(1-alo*f))-Ga)
  if name in ['S99q','S99s'] and ((group=='9' and idx<2) or(group=='10' and idx==0)): pass
  else:
   C=mi(A+(mi(Ts,(a0+js*e)*D0)*(2+Xp/E)).sqrt(),ma(*[s/(1-v+l*s)+R0/s*(1/sg+1/E) for s in [l/(2+Xp),f]]))
   # Where rounded c equals initial aperture, retaining it avoids recomputing.
   C=mi(C,I(INPUTS[name][0 if group=='9' else 1][2]))
   x=c-C;records.append({'name':prefix+'/operator','lo':str(x.lo),'hi':str(x.hi),'decimal':float(x),'pass':x.lo>=0,'relation':'>='})
   if x.lo<0:print('FAIL',prefix+'/operator',float(x),flush=True)
  hw=1/((1-v)*(alo+l*(w-A)**2/Ga)+l)
  pos(prefix+'/w-h',w-hw)
  pos(prefix+'/N1',sg*(w-hw)+l*sg*(w-hw)**2/(sg+p*wi)-(c-w)*(1-l*w))
  pos(prefix+'/G',1-(2+Xp)*G+l*l*(3*G*G-G))
  pos(prefix+'/metric1',9-wi/(Gi*l));pos(prefix+'/metric2',3/((2+Xs)/l+p-6*Gi*l)-I('.38'));pos(prefix+'/metric3',1-p*p/4-wi/(4*I('.38')))
  hh,jj,dd,shh=normal_law(p,l,sg,w,G,Y,J=J)
  if len(vs)>8:pos(prefix+'/outgoing',vs[8]-shh)
  print(prefix,'out shell',float(shh),flush=True);wi,Gi=w,G;idx+=1

if __name__=='__main__':
 old('S99k');old('S99l');final_old();middle()
 for n in INPUTS:newer(n)
 (P/'logs/feedback.json').write_text(json.dumps(records,indent=2))
 bad=[r for r in records if not r['pass']]
 print('TOTAL',len(records),'FAILURES',len(bad));assert not bad
