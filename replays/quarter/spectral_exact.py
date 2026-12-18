"""T268 reconstructed directly from G293/R262/T266a formulas, exact rationals."""
import sympy as s
from independent_exact import q,bern
k,t,theta=s.symbols('k t theta')
rows=[
 (87,'.34 .950 .216 .022 .024 .175 1.01025','.01160 .0205 1.93 .12 .138 .02848',87,None,'.0181-.004*k'),
 (68,'.40 .939 .239 .0284 .029 .181 1.0114','.01256 .025 2.017 .133 .152 .03175',68,None,None),
 (46,'.49 .905 .290 .039 .049 .240 1.0141','.01470 .042 2.00 .145 .210 .03750',46,None,None),
 (33,'.59 .875 .334 .048125 .07875 .340 1.018','.01570 .068 1.86 .18 .250 .04206',33,'.0305','.056-.011*k'),
 (30,'.60 .865 .334 .048125 .07875 .340 1.0185','.01665 .070 1.86 .18 .250 .04140',34,'.0305','.055-.012*k')]
def minquad(p,var):
 p=s.Poly(s.cancel(p),var);a,b,c=p.nth(0),p.nth(1),p.nth(2)
 assert p.degree()==2 and c>0
 return a-b*b/(4*c)
for dd,rr,rr2,den,v1,v2 in rows:
 sig,r,H,alpha,j,v,rho=map(q,rr.split());B,C,omega,N,S,P=map(q,rr2.split());B/=den
 V1=q(v1) if v1 else N*N
 V2=s.sympify(v2,rational=True) if v2 else N*N
 lam=1+sig;b0=q('.22');b1=q('.25');m=1-sig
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
 assert all(x>0 for x in (c1,c2,c3,c4,c5))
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
 assert min(margins)>0
 print('T268 exact PASS tangent d<=',dd,'sigma',sig,'five margins*1e6',*[float(x*10**6) for x in (c1,c2,c3,c4,c5)],'min quadratic margin*1e6',float(min(margins)*10**6),flush=True)
