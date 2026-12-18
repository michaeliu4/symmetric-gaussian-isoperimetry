"""Directed interval checks of all scalar angular-price rows in T259/T262."""
from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));rt=iv.sqrt
def hi(tag,v,cap):
 assert v.b<q(cap).a,(tag,v,cap)
 print(tag,'upper',float(v.b),'margin_lower',float((q(cap)-v).a))
def maximum(a,b):return a if a.a>b.b else b if b.a>a.b else iv.mpf([max(a.a,b.a),max(a.b,b.b)])
def qmax(c,b,a):
 out=maximum(c,c+b+a)
 if a.b<0:
  vertex=-b/(2*a)
  if vertex.b>=0 and vertex.a<=1:out=maximum(out,c-b*b/(4*a))
 return out
for eta,rho,A,C in [('.040','1.35','.05006','.148'),('.030','1.35','.05405','.146'),('.030','.65','.05832','.137')]:
 eta,rho,A=map(q,[eta,rho,A]);c=q('.18')**2/q('.444');
 zmax=qmax(c*(q('.752')+q('.102')*rho),c*q('.102')*rt(rho/q('.967')),A-c*q('.752'))
 upper=zmax+maximum((q('.18')*q('.6976'))**2/(4*A),(q('.111')+eta*rt(rho))/2)
 hi('T259-'+C,upper,C)
for rho,A,L,C,eta0,eta1 in [('1.56','.05095','.1457','.1771','.061','.044'),('1.56','.0545','.144','.173','.045','.035'),('1','.0592','.1378','.164','.045','.035'),('.75','.06235','.13375','.1592','.045','.035')]:
 rho,A,L,eta0,eta1=map(q,[rho,A,L,eta0,eta1]);c=q('.21468')**2/(4*L)
 zmax=qmax(c*(q('.773')+q('.1034')*rho),c*q('.1034')*rt(rho/q('.951')),A-c*q('.773'))
 upper=zmax+maximum((q('.22')*q('.6502'))**2/(4*A),(L+eta1*rt(rho))/2)
 hi('T262-b=.22-'+C,upper,C);hi('T262-b=0-'+C,A+(L+eta0*rt(rho))/2,C)
# Last scalar inequality producing C=.16 has no roots.
a=q('.178')*q('.005')/2+q('.0032');b=(q('.118')*(q('.178')+q('.005')))/2-q('.013');c=q('.118')**2/2
hi('T262-.16 negative discriminant',b*b-4*a*c,0)
print('All signed angular scalar-price rows pass.')
