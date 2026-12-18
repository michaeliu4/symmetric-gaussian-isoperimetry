"""Reconstruct R262 and T266a finite spectral certificates from G293 formulas."""
import sympy as s
from math import comb
q=s.Rational
k,t,th=s.symbols('k t theta')
def bc(poly,n):
 p=s.Poly(s.cancel(poly),k,domain=s.QQ);assert p.degree()<=n
 return [sum(p.nth(j)*q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def qmin(expr,var):
 p=s.Poly(s.cancel(expr),var,domain=s.QQ);assert p.degree()==2
 a,b,c=p.nth(0),p.nth(1),p.nth(2);assert c>0
 return a-b*b/(4*c)
rows=[
 ('R262-65',65,'.40','.939','.239','.0284','.029','.181','1.011','.01256','.025','2.017','.133','.152','.03175',6),
 ('R262-95',95,'.30','.960','.196','.016','.0222','.166','1.0086','.01046','.0164','1.82','.112','.126','.02570',6),
 ('R262-130',130,'.23','.960','.166','.0091','.0175','.151','1.0068','.00837','.0116','1.647','.096','.106','.02055',6),
 ('T266a-30',30,'.60','.865','.334','.048125','.07875','.34','1.0185','.01665','.070','1.86','.18','.25','.04140',18),
 ('T266a-32',32,'.595','.874','.331','.048125','.07875','.34','1.0185','.01665','.069','1.86','.18','.25','.04123',18),
 ('T266a-34',34,'.58','.874','.331','.048125','.07875','.34','1.0185','.01720','.066','1.86','.18','.25','.04139',18)]
for name,D,*data in rows:
 deg=data.pop();sig,r,H,al,j,v,rho,Bnum,C,w,N,S,P=map(q,data)
 b0=q('.18') if name.startswith('R') else q('.20');b1=q('.22');B=Bnum/(D if name.startswith('R') else D+4)
 V1=N*N if name.startswith('R') else q('.0305');V2=N*N if name.startswith('R') else q('.055')-q('.012')*k
 lam=1+sig;m=1-sig
 assert 0<r<1<rho and (1-al)*(1+r)>1
 FF=rho*rho*(th-1)/16-P*th-C*th*(lam-th)+th*(lam-th)**2/(4*w)+B*(D*(th+j)+(b1*b1*(th+j)**2+th*(th-lam+2*v)**2)/(4*j)+(th-lam+2*(sig+j-v))**2/(4*al))
 f0=-FF.subs(th,lam)/lam
 spectral=qmin((FF.subs(th,lam)-FF)/(lam-th),th)
 face=m*H*H-w*(H*H-C)**2+B*b0*b0-P
 corners=[]
 for h,b in [(0,b0),(H,b0),(H,b1)]:
  for kk in [q(1,2),q(1)]:
   F=1+r*(1-kk);ss=kk-b*h
   corners.append(ss-(rho-1)-(F+kk)/(1+r)*(h*h/F+r*ss)**2)
 phi=B*(1/V1-(t-V1)/V1**2+(t-V1)**2/(V1**2*H**2))+m*t-w*(t-C)**2-P+(rho-1)*(1-b1*(N+t/N)/2)
 phimin=qmin(phi,t)
 F=1+r*(1-k);Z0=(1-k)*(F+k);z=k*k+(1-al)*(1+r)*Z0
 A0=1+r-r*r*Z0;A1=D*A0+r*r*Z0;M=A1*F*F
 a0=B*z;a3=w+D*Z0/M
 a1=-w*C*C-P+(A0*(k*k-b1*k*S)-Z0*r*b0*S**3/F)/A1
 a2=m+2*w*C+(A0*((2*b1-b0)*b0-b1*k/S)-2*Z0*r*(k-3*b0*S/2)/F)/A1
 A=a0-a3*H*H*V2*V2;BB=a1+a3*(V2*V2+2*H*H*V2);CC=a2-a3*(2*V2+H*H)
 mb=bc(M,deg);abc=[bc(M*y,deg) for y in [A,BB,CC]];mins=[];cmins=[]
 for mm,aa,bb,cc in zip(mb,*abc):
  assert mm>0 and cc>0
  mins.append((aa-bb*bb/(4*cc))/mm);cmins.append(cc/mm)
 assert min([f0,spectral,face,min(corners),phimin,*mins])>0
 print(name,'five=',*[float(v) for v in [f0,spectral,face,min(corners),phimin]],'Cmin',float(min(cmins)),'normalized_quadratic_margins_x1e6=',*[round(float(v*10**6),4) for v in mins])
print('All six spectral rows passed exact QQ reconstruction; active rows are R262 130/95/65 and T266a 32.')
