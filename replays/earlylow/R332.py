from math import isqrt, factorial as fac, comb
from sympy import Rational as R, symbols, Poly, cancel
x=symbols('x')
def r(x):return R(str(x))
def sq(x,k=0,p=16):return R(isqrt(int(x*10**(2*p)))+k,10**p)
def M(n,h,k):
 v=sq((r('3.14159265358979')+k*r('1e-14'))/h,k)/2 if n%2==0 else 1/(2*h)
 for j in range(n%2,n,2):v*=(j+1)/(2*h)
 return v
def bn(p,L,H,n):
 c=Poly(p,x);assert c.degree()<=n
 b=[sum(c.nth(k)*comb(k,i)*L**(k-i)*(H-L)**i for k in range(i,n+1)) for i in range(n+1)]
 return min(sum(b[i]*R(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1))
def upper(a,p,q,g):
 h=(1+q+2*p*a/3)/2
 z=a*a*x**4/18
 P=x**2*(1+2*a*x/3+a*a*x**2/9)/2 if g else q*x**3*(1+a*x/6)/3
 c=Poly(P*(1-z+z*z/2)*sum((-p*x-a*x**3/3)**j/fac(j) for j in range(9)),x)
 return sum(y*M(j,h,int(bool(y>0))) for (j,),y in c.terms())
def lower(n,U):
 gamma,eta=(R(2,3),R(1,6)) if n==2 else (R(1,6),R(7,120))
 coeff=[[(R(1,4),2),(-U,1)],[(U/6,2),(-R(1,3),3),(gamma,1)],[(-U/36,3),(-R(1,12),4),(-eta,2)],[(-R(1,108),5)],[(-R(1,2592),6)]]
 S=0
 for i,v in enumerate(coeff):
  y=sum(c*M(n+j,R(5,4),int(bool(c<0))) for c,j in v)
  S+=x**i*y/M(n,R(5,4),int(bool(y>=0)))
 s=M(n,R(5,4),0)*(1+S+S**2/2+S**3/6)
 return s*({2:R(1,2),3:(1-U*x)/3,5:(1-U*x)**2/6}[n])
def coherent(h,Bm,Bp,t,g):
 u=[sq(2-Bp,0,4),sq(2-Bm,1,4)]
 d=1-x*x;V=1+x*x
 c=h*V**5* (u[0]*d+V)**2*(u[1]*d+V)**2
 for i,j in enumerate([r('1.253315'),1,r('1.253315'),2,3*r('1.253315')]):
  m=i+1; U=u[i%2]
  c-=(-g)**i*j/fac(i)*(2*x+t*d)*d*V**(5-m)*(u[1-i%2]*d+V)**2/(2*U**(m+2))*sum((2*k+2 if k<m else m)*(U*d)**(m-k)*V**k for k in range(m+1))
 c=Poly(c,x).as_expr()
 return [float(y) for y in (u+[bn(c,r(l),r(h),18) for l,h in [(0,.2),(.2,.4),(.4,1)]])]
def run(a,b,t,h,p=.2784,U=.282,c=.2772,g=.256):
 a,b,t,h,p,U,c,g=map(r,[a,b,t,h,p,U,c,g])
 Bm,Bp=p*a,U*b
 F=upper(a,p,1-p*a,0);G=upper(a,p,1-Bp,1)
 m=bn(lower(2,U),a,c,12);n=bn(lower(3,U)+r('.095')*x,a,c,13);j=bn(lower(5,U),a,b,14)
 print('results for',a,b, 'F,G,-g1,F0,f3,ell,d0',*[float(y) for y in (F,G,m,n,j,1-j/F,n-r('.095')*(b+c)/2+p*m)])
 print('Bp,Bm,t,h',float(Bp),float(Bm),float(sq(1-Bm,1)),float(h),coherent(h,Bm,Bp,t,g))
def dens(a,p,e,t):
 a,p,e,t=map(r,[a,p,e,t])
 w=x/a;C=1+e*w;T=1+x/3+x*x/(36+6*x);J=1/T+x
 j0=J/T**2;j1=J*(J-T)*2*T/(T*T-1)
 X=(T-1)*w*(p+(T+1)*w/2)
 vals=[2*C*(C-j0)*(1+X/3)-(C-j1)**2,C*(1+X)-j1,C*(1+X+X**2/2+X**3/6)-j0-j1*X]
 for i,f in enumerate(vals):
  z=cancel(f/x)
  y,v=z.as_numer_denom()
  B=Poly(v,x)
  assert min(B.all_coeffs())>=0 and B.nth(0)>0
  c=Poly(y,x)
  n=c.degree()
  if i:
   rr=Poly(c.set_domain("QQ").shift(t),x).all_coeffs()
  else:
   rr=[sum(c.nth(j)*t**j*comb(n-j,k-j) for j in range(k+1)) for k in range(n,-1,-1)]
  assert min(rr)>0
  print(n,float(min(rr)/rr[-1]))





dens(.289,.3176,.072,.388)
run(.2748,.289,.953,.133,p=.3349,U=.341,c=.3329,g=.262)
run(.2748,.289,.953,.133,p=.3349,U=.336,c=.320,g=.262)
run(.2652,.2795,.957,.134,p=.3176,U=.3229,c=.3159,g=.245)
run(.2652,.2795,.957,.134,p=.3176,U=.3188,c=.3052,g=.245)
def joint(p,G,h,bid):
 p,G,h,bid=map(r,[p,G,h,bid])
 root=r(1.549)
 s0=r(.949);t=r(.957)
 B=p/r(7.56);w=r(.53)
 cut=[0,.5,p/r(.40),R(100,99),1.18625,1.5,3]
 cut=list(map(r,cut))
 for j,L in enumerate(cut):
  V=r(1.06)+x/2 if j<3 else r(.766)+r(.78)*x
  D=r(1.253315)*(x+t)*(2*root+V)/(2*root**3*V*(root+V)**2)
  v=r(.99)*x if j<3 else 1
  rem=(1-v)*h+v*D
  if j==6:rem+=(r(.812)/x+2*r(.289)/(3*x*x))/((x-t)**2*(x+t))
  ang=0
  if j<2:ang=R(4,27)*r(1.45)*x**3*(1-r(.40)*x/p)/((x-s0)**2*(x+s0))
  elif j==4:ang=w*x**2*(x-r(1.18625))/((x-t)**2*(x+t))
  elif j>=5:ang=w
  diff=cancel(bid+r(.09)/(x+t)-G*rem-B*ang)
  c,d=map(lambda z:Poly(z,x),diff.as_numer_denom())
  if d.eval(L)<0:c,d=-c,-d
  assert c.eval(L)>0
  if j==6:
   vals=min(c.shift(L).all_coeffs())/c.eval(L)
   assert min(d.shift(L).all_coeffs())>=0
  else:
   vals=bn(c.as_expr(),L,cut[j+1],c.degree())/c.eval(L)
   assert bn(d.as_expr(),L,cut[j+1],d.degree())>0
  assert vals>0;print(j,c.degree(),float(vals))
joint(.341,1.85,.133,.163)
joint(.3229,1.71,.134,.146)
