"""T268 reconstructed directly from G293/R262/T266a formulas, exact rationals."""
import sympy as s
from math import comb
def q(x): return s.Rational(str(x))
def bern(p,v,a,b,n=None):
    x=s.Symbol('x');poly=s.Poly(s.expand(p.subs(v,a+(b-a)*x)),x)
    c=[poly.nth(i) for i in range(poly.degree()+1)]
    n=max(n or 0,len(c)-1)
    return [sum(c[j]*s.Rational(comb(i,j),comb(n,j)) for j in range(min(i,len(c)-1)+1)) for i in range(n+1)]
k,t,theta=s.symbols('k t theta')
rows=[(68,'.40 .939 .239 .0284 .029 .181 1.0114','.01256 .025 2.017 .133 .152 .03175',68,None,None)]
def minquad(p,var):
 p=s.Poly(s.cancel(p),var);a,b,c=p.nth(0),p.nth(1),p.nth(2)
 assert p.degree()==2 and c>0
 return a-b*b/(4*c)
for dd,rr,rr2,den,v1,v2 in rows:
 sig,r,H,alpha,j,v,rho=map(q,rr.split());B,C,omega,N,S,P=map(q,rr2.split());B/=den
 assert 0<r<1<rho and (1-alpha)*(1+r)>1
 assert min(H,alpha,j,v,B,C,omega,N,S,P)>0
 assert dd>2 and H*H>0
 V1=q(v1) if v1 else N*N
 V2=s.sympify(v2,rational=True) if v2 else N*N
 lam=1+sig;b0=q('.25083684');b1=q('.25341739');m=1-sig
 FF=rho*rho*(theta-1)/16-P*theta-C*theta*(lam-theta)+theta*(lam-theta)**2/(4*omega)
 FF+=B*(dd*(theta+j)+(b1*b1*(theta+j)**2+theta*(theta-lam+2*v)**2)/(4*j)+(theta-lam+2*(sig+j-v))**2/(4*alpha))
 c1=-FF.subs(theta,lam)/lam;c2=minquad(s.cancel((FF.subs(theta,lam)-FF)/(lam-theta)),theta)
 c3=m*H*H-omega*(H*H-C)**2+B*b0*b0-P
 corners=[]
 for kk in (q('.5'),q(1)):
  for hh,bb in ((0,b0),(H,b0),(H,b1)):
   fs=1+r*(1-kk);ss=kk-bb*hh
   corners.append(ss-(rho-1)-(fs+kk)/(1+r)*(hh*hh/fs+r*ss)**2)
 c4=min(corners)
 phi=B*(1/V1-(t-V1)/V1**2+(t-V1)**2/(V1**2*H**2))+m*t-omega*(t-C)**2-P+(rho-1)*(1-b1*(N+t/N)/2)
 c5=minquad(phi,t)
 print("scalar signs", dd, [float(x) for x in (c1,c2,c3,c4,c5)],flush=True)
 F=1+r*(1-k);Z0=(1-k)*(F+k);zz=k*k+(1-alpha)*(1+r)*Z0
 A0=1+r-r*r*Z0;A1=dd*A0+r*r*Z0;M=A1*F*F
 a0=B*zz;a3=omega+dd*Z0/(A1*F*F)
 a1=-omega*C*C-P+(A0*(k*k-b1*k*S)-Z0*r*b0*S**3/F)/A1
 a2=1-sig+2*omega*C+(A0*((2*b1-b0)*b0-b1*k/S)-2*Z0*r*(k-3*b0*S/2)/F)/A1
 bb=bern(M,k,0,1,20)
 aa=bern(s.cancel(M*(a0-a3*H*H*V2*V2)),k,0,1,20)
 cc=bern(s.cancel(M*(a1+a3*(V2*V2+2*H*H*V2))),k,0,1,20)
 ee=bern(s.cancel(M*(a2+a3*(-2*V2-H*H))),k,0,1,20)
 assert min(bb)>0 and min(ee)>0
 margins=[aa[i]/bb[i]-cc[i]**2/(4*ee[i]*bb[i]) for i in range(21)]
 assert all(x>0 for x in (c1,c2,c3,c4,c5)) and min(margins)>0
 print("all signs pass: True",flush=True)
 print('T268 copied-parameter test tangent d<=',dd,'sigma',sig,'five margins*1e6',*[float(x*10**6) for x in (c1,c2,c3,c4,c5)],'min quadratic margin*1e6',float(min(margins)*10**6),flush=True)
