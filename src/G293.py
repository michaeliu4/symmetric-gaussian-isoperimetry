# Pure rational coefficient comparisons for G293; no surface, rank, radius or pressure search.
import sympy as sy
from math import comb
from fractions import Fraction as Q
X,K=sy.symbols("x k")
P0=lambda e:sy.Poly(e,X,K,domain=sy.QQ)
r=sy.Rational
x=P0(X);k=P0(K)

def terms():
 rho=r("1.0185")-x*r(".004"); r0=r(".857")+x*r(".05")
 H=r(".3475")-r(".0515")*x
 C=r(".0748")-r(".0534")*x+r(".0186")*x*x
 w=r("1.86")+r(".43")*x
 al=r("1.54")
 B=r(".01665")+r(".0005")*x-r(".00188")*x*x
 S=r(".25")-r(".10")*x+r(".04")*x*x
 j=r("2.52")+r(".8")*x-r(".14")*x*x
 v=r(".34")
 P=r(".04216")-r(".00231")*x-r(".00259")*x*x
 V=r(".0305")-r(".011")*x+r(".0035")*x*x
 # d here means D+4 (called n0 in manuscript). j, al, B are numerator polynomials.
 D=28+20*x;d=D+4;b0=r(1,4);b=r(341,1000)
 sig=r(784,1000)-r(6,1000)*D;m=1-sig;L=1+sig;s=sig*d+j
 # integrated signed gap
 W=4*w*j*al*d
 A0=(rho**2*r(1,16)-P)*W+B*(4*w*j*al*D+w*j*(4*(s-v*d)-L*d)+w*al*(b*b*(L*d+2*j)+4*v*v*d))
 A2=(B*w+j)*al*d
 A1=C*W+B*w*d*((b*b+4*v)*al+j)-A2*L
 FF=4*j*al*d*d*(P*L-rho**2*sig*r(1,16))-B*(4*j*al*(D*d*L+D*j)+al*b*b*(L*d+j)**2+4*j*(s-v*d)**2+4*al*L*v*v*d*d)
 # high
 HS=r('.18')-r('.035')*x
 H0=2*HS*(B*V+d*V**2*(m*V-w*(V-C)**2-P+rho-1))*H**2-(rho-1)*b*(HS**2+V)*d*V**2*H**2
 H1=2*HS*(-B+d*V**2*(m-2*w*(V-C)))*H**2-(rho-1)*b*d*V**2*H**2
 H2=2*HS*(B-w*d*V**2*H**2)
 cap=d*(m*H*H-w*(H*H-C)**2-P)+B*b0**2
 cc=[]
 for h,bb in [(P0(0),b0),(H,b0),(H,b)]:
  for y in [r(1,2),1]:
   F=1+r0*(1-y);Z0=F+y
   ss=y-bb*h
   cc.append((ss-(rho-1))*(1+r0)*F**2-Z0*(h*h+r0*ss*F)**2)
 # low
 F=1+r0*(1-k);Z0=(1-k)*(F+k);Z=Z0*(1+r0)
 A=D*(1+r0)-(D-1)*r0*r0*Z0
 z=d*k*k+(d-al)*Z
 A0m=1+r0-r0*r0*Z0;B0=2*Z0*r0
 den=F**2*A*S
 delta=(m+2*w*C)*den+A0m*F**2*((2*b-b0)*b0*S-b*k)+B0*F*S*(r(3,2)*S*b0-k)
 pp=w*den+Z0*D*S
 c=(-P-w*C*C)*den+A0m*F**2*S*(k*k-b*k*S)-r(1,2)*B0*F*b0*S**4
 return [(cap,), (FF,), (A0,A1,A2), (H0,H1,H2)] + [(f,) for f in cc] + [(B*z*den,d*d*H**2*c,d*d*H**4*delta,d*d*H**6*pp)]
def bc(N,a,h):
 return [[sum(comb(i,q)*a**(i-q)*(h-a)**q*Q(comb(j,q),comb(N,q)) for q in range(min(j,i)+1)) for i in range(N+1)] for j in range(N+1)]
def bern(L,xa=-Q(95,100),xb=Q(95,100),ka=Q(1,2),kb=Q(1),):
 XN=18; KY=6 if len(L)==4 else 0
 Xmat=sy.Matrix(bc(XN,xa,xb)); Ymat=sy.Matrix(bc(KY,ka,kb)).T
 out=[]
 for pol in L:
  mat=sy.zeros(XN+1,KY+1)
  for (i,j),v in pol.terms():mat[i,j]=v
  out.append(Xmat*mat*Ymat)
 return out

V=terms()
for i,v in enumerate(V[:-1]):
 U=bern(v)
 if len(v)==1:
  lo=min(U[0]); assert lo>0
  print(i,float(lo))
 else:
  p,q,t=U
  lo=min(t); disc=min(4*a*c-b*b for a,b,c in zip(p,q,t))
  assert lo>0 and disc>0
  print(i,float(lo),float(disc))
for x0,x1 in [(Q(0),Q(1,4)),(Q(1,4),Q(4,9)),(Q(4,9),Q(1))]:
 def vals(a,b,c,d):
  Delta=c*c+3*d*b;Y=27*d*d*a+9*d*c*b+2*c**3
  return (a,d,a+b+c-d,Y,Y*Y-4*Delta**3)
 mins=[min(z) for z in zip(*(vals(*z) for z in zip(*bern(V[-1],ka=x0,kb=x1))))]
 assert min(mins)>0
 print(x0,x1,*map(float,mins))
