"""Directed interval replay of first entry tables S15 and S22 (80 digit intervals)."""
from mpmath import iv
iv.dps=80
q=lambda a:iv.mpf(str(a))
rt=iv.sqrt
def check(label,lhs,rhs):
 rhs=q(rhs); assert lhs.b<rhs.a,(label,lhs,rhs)
 print(label,'upper',float(lhs.b),'target',float(rhs.a),'margin_lower',float((rhs-lhs).a))
def lower(label,lhs,rhs):check(label,-lhs,-q(rhs))
for name,b,P,h,rows in [
 ('S15','.18','1.14','.967',[
 ['2.70','1','1.95','4.083','3.692','3.02','.940','1.600','.932','.41','1.61'],
 ['1.61','.41','1.41','2.839','2.270','1.56','.750','.888','.956','.343','1.43'],
 ['1.43','.343','1.35','2.634','2.180','1.48','.734','.816','.959','.338','1.412']]),
 ('S22','.22','1.15','.951',[
 ['3','1','2.95','4.461','4.62','0','1.32','2.231','.832','.73','2'],
 ['2','.73','1.79','3.308','3.21','4.18','.97','1.45','.906','.53','1.68'],
 ['1.68','.53','1.591','2.939','2.72','2.87','.884','1.18','.920','.49','1.60'],
 ['1.60','.49','1.547','2.847','2.637','2.69','.863','1.12','.923','.476','1.58']])]:
 b,P,h=map(q,[b,P,h]);z=b*b
 for idx,row in enumerate(rows):
  w,r,l,K,J,tau,A,L,m,rr,ww=map(q,row);tag=f'{name}-{idx+1}'
  check(tag+' l',1/((1-z*z)*(1-b*w)),row[2]);check(tag+' K',(1+P*w)/(1-z*z),row[3])
  al=2/K-z
  check(tag+' J',(q(4)/3+b*(l+rt(l/h)))*(1/(1-q('.625')*b)+r*r/(q(4)/3*h)),row[4])
  lower(tag+' A denominator',al-2*z/A,0);check(tag+' A',q('.62')+z*J/(al-2*z/A),row[6])
  if row[5]!='0':
   lower(tag+' tau denominator',1-b*rt(J*l)-z*l,0)
   check(tag+' tau',q('.62')/(1-b*rt(J*l)-z*l)**2,row[5]);check(tag+' L',l*tau/(1+al*l*tau),row[7])
  else:check(tag+' L',K/2,row[7])
  loss=A if row[5]=='0' else (1-al*L)*tau/4
  mm=rt(1-z*(1+(2-1/K)*L+loss/h));lower(tag+' m',mm,row[8])
  check(tag+' r',b/mm*(1+A/h*(1+z*J*K/(4*h))),row[9])
  Q1=z*(1+(1-1/K)*L);M=1/(2+Q1/(1-b*w));check(tag+' w-next',b+rt(A/M),row[10])
print('All seven entry rows passed directed intervals.')
