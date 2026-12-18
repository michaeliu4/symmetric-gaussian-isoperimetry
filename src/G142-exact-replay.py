import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
def bintrans(n,l,r):
 l=R(l)
 if r==None:r1=R(1)
 else:r1=R(r)-l
 m=lcm(l.q,r1.q)
 h=lcm(*(comb(n,i) for i in range(n+1)))
 mat=np.empty((n+1,n+1),object)
 for j in range(n+1):
  for i in range(n+1):
   m0=int(l*m);m1=int(r1*m)
   mat[j,i]=sum(comb(i,k)*m0**(i-k)*m1**k*m**(n-i)*comb(j,k)*(h//comb(n,k)) for k in range(min(j,i)+1)) if r!=None else (comb(i,j)*m0**(i-j)*m**(n-i+j)*h if i>=j else 0)
 return mat,h*m**n
def bounds(poly,vars,degs,steps):
 p=Poly(poly,*vars).clear_denoms(convert=True)
 a=np.zeros(tuple(1+i for i in degs),dtype=object)
 for e,v in p[1].terms():a[e]=int(v)
 for i,(n,s) in enumerate(zip(degs,steps)):
  M,k=bintrans(n,*s); a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
  if not i:div=int(p[0])
  div*=int(k)
 return a.min()/div


# G141 angle remnant and G142 new gamma recurrence
L=['.47','.50','.52','.54','.60','.67']
print([bounds((t**3-R('.14'))**2/2+R('.00005')-28*t**2*(1-t*t)*(t-R('.47'))**4,[t],[8],[(a,c)]) for a,c in zip(L,L[1:])])
mu=lambda x:1+x/4+x**2/32-R('.04')*x**3
N=S.cancel((1+2*t)**6/t**4*((1+t)**2*mu(t/(1+2*t))**2-(1+2*t)*mu(t)**2))
print(bounds(N,[t],[9],[(0,'.145')]))
b,x,t=S.symbols('b x t')

q=x*x
A=q/12-R(7)/360*q**3
H=4*R('.527')*R('1.772')*(A-q*q/288-R('.00001')-R('.0837')*b*b-R('.17')*b*(x-b))-R('.30')*(x-b)**2
print(bounds(H,[b,x],[2,6],[(0,'.065'),('.30','.38')]))

b,x,t=S.symbols('b x t')

z=S.Symbol('z')
q,B,e,Be=S.symbols('q B e Be')
v=1-z;p=1+v*t*t;w=(t-1)*(1+v*t)
def T(M,L):
 g=1+R(M)*(t-1)+R(L)*(t-1)**2
 gp=g.diff(t)
 G=w.diff(t)*g-w*gp
 N=-q*v*t*(2*t*G*g+t*t*p*(G.diff(t)*g-2*G*gp))+(p*p+z*t*(v*t*t-1))*p*g*G+v*t*p*p*g*g*w+v*t*((B*p+2*z*t)*w-(Be*p+2*z*t*e)*g)*g*g
 H=N*((p+4*v*t*t)*g+3*t*p*gp)-N.diff(t)*t*p*g
 Q=R('.145');A=R('.065')**2
 intervals=[(1,1),(0,Q),(0,A),(R('-.07'),R('.02')),(-R('.07')*A,R('.02')*A)]
 co=Poly(H,q,B,e,Be)
 rows=[(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
 Hs=[co.coeff_monomial(row) for row in rows]
 print(M,L)
 for seg in [(0,1),(1,None)]:
  m,n=16,5;M0,k=bintrans(m,*seg);M1,l=bintrans(n,0,'.025')
  A=[]
  for h,(x0,x1) in zip(Hs,intervals):
   D,P=Poly(h,t,z).clear_denoms(convert=True)
   a=np.zeros((m+1,n+1),dtype=object)
   for (i,j),c in P.terms():a[i,j]=int(c)
   Z=(M0@a@M1.T)/(k*l*D)
   A.append(np.minimum(x0*Z,x1*Z))
  ans=sum(A);ans=ans[:14,:] if seg[1]==None else ans;print(seg,float(ans.min()),np.unravel_index(ans.argmin(),ans.shape))

T('.805','.320')
b,x,t=S.symbols('b x t')

z=S.Symbol('z')
q,B,e,Be=S.symbols('q B e Be')
v=1-z;p=1+v*t*t;w=(t-1)*(1+v*t)
def T(M,L,C,D):
 g=1+R(M)*(t-1)+R(L)*(t-1)**2-R(C)*(t-1)**3-R(D)*(t-1)**4
 gp=g.diff(t)
 G=w.diff(t)*g-w*gp
 N=-q*v*t*(2*t*G*g+t*t*p*(G.diff(t)*g-2*G*gp))+(p*p+z*t*(v*t*t-1))*p*g*G+v*t*p*p*g*g*w+v*t*((B*p+2*z*t)*w-(Be*p+2*z*t*e)*g)*g*g
 H=N*((p+4*v*t*t)*g+3*t*p*gp)-N.diff(t)*t*p*g
 Q=R('.145');A=R('.065')**2
 intervals=[(1,1),(R('.09'),Q),(0,A),(R('-.07'),R('.02')),(-R('.07')*A,R('.02')*A)]
 co=Poly(H,q,B,e,Be)
 rows=[(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
 Hs=[co.coeff_monomial(row) for row in rows]
 print(M,L)
 for seg in [(0,'.25'),('.25','.5'),('.5','.75'),('.75',1)]:
  m,n=22,5;M0,k=bintrans(m,*seg);M1,l=bintrans(n,0,'.025')
  A=[]
  for h,(x0,x1) in zip(Hs,intervals):
   D,P=Poly(h,t,z).clear_denoms(convert=True)
   a=np.zeros((m+1,n+1),dtype=object)
   for (i,j),c in P.terms():a[i,j]=int(c)
   Z=(M0@a@M1.T)/(k*l*D)
   A.append(np.minimum(x0*Z,x1*Z))
  ans=sum(A);ans=ans[:14,:] if seg[1]==None else ans;print(seg,float(ans.min()),np.unravel_index(ans.argmin(),ans.shape))

T('.805','.320','.110','.045')
b,x,t=S.symbols('b x t')
a=R('.905');e=R('.49');c=R('.22');j=R('.57');l=R('1.0015');d=l**10-1
for region in [0,1,2,3]:
 s=t if region in (0,3) else t**10
 f=e+c*(s-1)+(j-c)*(s-1-d)*int(region==2)
 if region in (0,3):
  h=a+R('.14')*(1-s)+R('.235')*(1-s*s)
  p=s*s*(R('.083')+R('.043')*s+R('.054975')*s*s)
 else:
  h2=a*a/t**15
  p=(1-a*a)*t**2+R('1.06')*(R('.75')*a)**2/R('1.7')*(t*t-t**-15)+(j*j+R('.0065'))/R('1.8')*(t**20-t*t)-(j*j-c*c)/R('1.8')*t**2*((t if region==1 else l)**18-1)
 for B in [b*b/2,b*b]:
  u=b*x;g=lambda z:1+R('.785')*(z-1)+(R('.320') if region==0 else R('.330'))*(z-1)**2
  if region==0:
   q0=g;g=lambda z:q0(z)-R('.082')*(z-1)**3-R('.030')*(z-1)**4
  gm=g(s*(1+u/2));gp=gm+u*u*s*(R('.82') if region==0 else R('.125')+R('.67')*s)/8
  Dm=R('.0001')-R('.14')*b+R('.21')*B;Dp=R('.00155')-R('.128')*b+R('.22')*B
  dd=s*s-1+u*s
  if region in (0,3):
   F=(s*s-1)*(f*f-e*e+R('.1081')*B)+R('.98')*B*(f-e)
   d1=s*s*((s*s-1)*Dm+u*s*Dp)
   A=(s*s-1)*(h*h*(1+u*s)+p)+u*s*(h*h*(1+u*s+R('1.352')*u*u*s*s)+p)
   H=(s*s-1)*(1+R('.132')*x*x)*gp+u*s*(1+R('.010')*x*x)*gm
   w=(s-1)**2+u*u/4;fac=gp*gm;cuts=[0,'.75'] if region==0 else ['.75',1];degs=(11,11,15) if region==0 else (7,7,11)
  else:
   F=(s*s-1)*(f*f-e*e+R('.1077')*B)+R('.979')*B*(f-e)
   d1=dd*Dp; A=dd*(h2*(1+u*s+R('1.352')*u*u*s*s)+p)
   H=t**15*dd*(1+R('.010')*x*x)
   w=(s-1+u/2)**2;fac=t**15*gp;cuts=[1,l] if region==1 else [l,'1.025','1.065',None];degs=(5,5,75)
  T=fac*((R('.15')*(x-R('.066'))**2-(R('.50')*(x-R('.14'))**2+R('.00005'))*b*s**3)+F-d1-A-R('.0048')*(1+s)*w-R('.02')*(s-1)**4*int(region in (1,2)))+H
  for binx in [('.1','.2'),('.2','.3')]:print(binx,region,B,[bounds(T,[b,x,t],degs,[(0,'.065'),binx,(u,v)]) for u,v in zip(cuts,cuts[1:])])

b,x,t=S.symbols('b x t')
a=R('.905');e=R('.49');c=R('.22');j=R('.57');l=R('1.0015');d=l**10-1
for region in [0,1,2,3]:
 s=t if region in (0,3) else t**10
 f=e+c*(s-1)+(j-c)*(s-1-d)*int(region==2)
 if region in (0,3):
  h=a+R('.14')*(1-s)+R('.235')*(1-s*s)
  p=s*s*(R('.083')+R('.043')*s+R('.054975')*s*s)
 else:
  h2=a*a/t**15
  p=(1-a*a)*t**2+R('1.06')*(R('.75')*a)**2/R('1.7')*(t*t-t**-15)+(j*j+R('.0065'))/R('1.8')*(t**20-t*t)-(j*j-c*c)/R('1.8')*t**2*((t if region==1 else l)**18-1)
 for B in [b*b/2,b*b]:
  u=b*x;g=lambda z:1+R('.805')*(z-1)+R('.320')*(z-1)**2
  if region==0:
   q0=g;g=lambda z:q0(z)-R('.110')*(z-1)**3-R('.045')*(z-1)**4
  gm=g(s*(1+u/2));gp=gm+u*u*s*(R('.81') if region==0 else R('.165')+R('.66')*s)/8
  Dm=R('.0001')-R('.14')*b+R('.21')*B;Dp=R('.00155')-R('.128')*b+R('.22')*B
  dd=s*s-1+u*s
  if region in (0,3):
   F=(s*s-1)*(f*f-e*e+R('.1081')*B)+R('.98')*B*(f-e)
   d1=s*s*((s*s-1)*Dm+u*s*Dp)
   A=(s*s-1)*(h*h*(1+u*s)+p)+u*s*(h*h*(1+u*s+R('1.352')*u*u*s*s)+p)
   H=(s*s-1)*(1+R('.135')*x*x)*gp+u*s*(1+R('.011')*x*x)*gm
   w=(s-1)**2+u*u/4;fac=gp*gm;cuts=[0,'.35','.50','.75'] if region==0 else ['.75',1];degs=(11,11,15) if region==0 else (7,7,11)
  else:
   F=(s*s-1)*(f*f-e*e+R('.1077')*B)+R('.979')*B*(f-e)
   d1=dd*Dp; A=dd*(h2*(1+u*s+R('1.352')*u*u*s*s)+p)
   H=t**15*dd*(1+R('.011')*x*x)
   w=(s-1+u/2)**2;fac=t**15*gp;cuts=[1,l] if region==1 else [l,'1.025','1.04','1.05','1.065',None];degs=(5,5,75)
  T=fac*((R('.30')*(x-b)**2-(R('.10')+R('.30')*b*s**3)*(x-R('.066'))**2)+F-d1-A-R('.0052')*(1+s)*w-R('.02')*(s-1)**4*int(region in (1,2)))+H
  def adj(w):return T+(fac*R('.30')*b*s**3*(x-R('.066'))**2 if region==2 and str(w) in ['1.025','1.04'] else 0)
  print(region,B,[bounds(adj(u),[b,x,t],degs,[(0,'.065'),('.3','.38'),(u,v)]) for u,v in zip(cuts,cuts[1:])])
