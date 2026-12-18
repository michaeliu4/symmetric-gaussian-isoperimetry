from sympy import *
from math import comb
r=Rational
s,t=symbols("s t")
q=s*s
def minb(g,l,h,n=16):
 l=r(str(l));a=Poly(expand(g).subs(s,l+t*(r(str(h))-l if h else 1)),t);assert a.degree()<=n
 if not h:return min(a.all_coeffs())
 return min(sum(a.nth(i)*comb(j,i)/comb(n,i) for i in range(j+1)) for j in range(n+1))
TBL=[(0,100,0,705,1140,100,0),(100,150,0,710,1080,100,0),(150,200,24,660,790,100,28),(200,250,88,535,980,100,53),(250,300,145,470,910,100,27),(300,350,197,360,780,100,49),(350,380,245,340,740,100,35),(380,400,274,280,600,100,60),(400,450,292,265,520,100,63),(450,500,335,230,480,100,85),(500,1000,380,0,0,250,0)]
for D,F in [(31,18),(42,30)]:
 for row in TBL:
  x,X,j,w,a,c,p=(r(o,1000) for o in row)
  if D==42 and x<r('.5'):continue
  if D==42:c=r('.15')
  d=r('1.41')+r('1.95')*(q-1)+r('8.5')*(s-1)**2*(s+1)+D*q*j*j
  dd=(d+16*q)*(1+s)-r(500,147)*q
  mini=[1e9,1e9]
  cuts=[0,.5,.75,1,1.25,1.5,1.75,2,3,None]
  for i,(l,h) in enumerate(zip(cuts,cuts[1:])):
   e=p
   if x==r('.5'):
    if l<.75:e=r(785 if D==31 else 769,1000)
    elif l<1.5:e=(740-290*(s-1)-190*(s-1)**2)/1000 if D==31 else (702-310*(s-1)-230*(s-1)**2)/1000
    else:e=r('.53')
   if l<1:
    den=(1+q)**2*(3+q);num=w*16
   else:
    den=s**9;num=w*(q*q+a*q*(q-1)+a*a*(q-1)**2/2)
   g=(r('.012')*den+num)*d-(1-e)**2*den
   m=minb(g,l,h);mini[0]=min(mini[0],float(m))
   assert m>=0,('W',x,i,float(m))
   for z in [max(0,x-r('.100')),max(r('.1') if x==0 else r(0),X-r('.064'))]:
    for T in ([r('.02')*(s-1)**4,r('.11')*s] if l>=1 else [0]):
     g=(F*(c*z*z+T)-e**2)*dd-F*z*z*q*q*(1+s)
     if g==0:continue
     m=minb(g,l,h);mini[1]=min(mini[1],float(m))
     assert m>=0,('B',x,z,i,float(m))
  print(row[0],mini)
