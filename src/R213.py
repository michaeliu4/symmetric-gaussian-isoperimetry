from sympy.polys.rings import ring
from sympy import QQ, integer_nthroot
from math import comb
R,v=ring('v',QQ)
f=lambda x:QQ(str(x))
def B(p,N=0):
 p=R(p); c,p=p.clear_denoms()
 n=max(N,p.degree())
 return min(QQ(sum(comb(n-i,k-i)*int(p[(i,)]) for i in range(k+1) if (i,) in p),c*comb(n,k)) for k in range(n+1))
def pw(x,m,n):
 M=10**12
 y=(x**m)*(M**n)
 a=int(integer_nthroot(int(y.numerator)//int(y.denominator),n)[0])
 return QQ(a,M),QQ(a+1,M)
s0=list(map(f,[1.14,1.18,1.23,1.29,1.36,1.44,1.55]))
ns=[f(1.054)+QQ(3,7)*f(.025),*map(f,[1.079,1.13,1.175,1.208,1.225,1.225])]
mu=f(.04675)
def bet(z):
 b=(z-f('.25'))/f('.71')
 r=b**2*(1+(1-b)*(f('.18')+f('.40')*b+f('.30')*b**4))
 d=(f('2.36')*b+f('.66')*b**2-f('1.6')*b**3+f('1.8')*b**5-f('2.1')*b**6)/f('.71')
 e=f('.20')*(2*r-1+f('.4')*r**5*(6-7*r))
 return r,d,e

def check(lst):
 mn=min(B(y) for y in lst)
 assert mn>=0,float(mn)
 return float(mn)
def rad():
 for j in [0,1]:
  l,h=(1/s0[1],1/s0[0]) if not j else (1/s0[-1],1/s0[1])
  u=l+(h-l)*v
  def upow(m,n,d=0):
   x=QQ(m,n);a,b=pw(h,m,n);r=1;vals=1
   for k in range(1,13):
    r=r*(x-k+1)*(u/h-1)/k
    vals+=r
   return vals*(b if d else a)+QQ(1 if d else -1,10**7)
  f0=f(.10)+f(.47525)*u-j*f(.015)*(1-f(1.18)*u)
  jl=[upow(7,10,i)*f(.623) for i in [0,1]]
  de=[(f(1.28)-f(.89)*upow(7,10,1-i))*u**2-f(.35)*(u-QQ(1,8)) for i in [0,1]]
  jh=f(.35)*(u-QQ(1,4))
  fl=f(.57)+f(.08)*j
  fh=f(.67)+f(.065)*j
  ph=(f(.67)**2*u+f(.1225)*(u-QQ(1,8))+j*(f(.735)**2-f(.67)**2)*u*(1-f(1.18)*u))
  ps=[]
  for i in (0,1):
   c4=(f(.65)**2-f(.57)**2)/f(1.82)
   p=f(.429)/f(1.82)+[f(.20954),f(.20956)][i]*upow(91,50,i)-[f(.2604),f(.26038)][i]*upow(17,5,1-i)
   p+=(not j)*c4*(pw(f(1.18),91,50)[i]*upow(91,50,i)-1)
   ps.append(p)
  pl=[ps[0]-f(.083478)*u**2,ps[1]-f(.075688)*u**2]
  th=f(.262)*f(.65);lhi=f(.181) if j else f(.11)
  rows=[
   ph-u*(pl[1]+f(.30)),
   f(.82)*ps[0]-f(.083478)*u**2-f(.06)*u**2*jl[1]**2-f(.0065)-f(.10),
   (f(.284)-f0*f0)*u*(u-th)-de[1]**2,
   u*(u-th)*(f(.18)-2*f0*(fh-fl))-2*de[1]*(u**2*jl[1]-jh),
   (lhi-pl[1]-2*f0*fl)*u+ph+2*u*de[0]*jl[0],
   ((pl[0]+2*f0*fl)*u-ph)*(u-th)-2*u*u*de[1]*jl[1],
   de[0],u*u*jl[0]-jh, 
  ]
  print("rad",j,[float(B(y)) for y in rows]);check(rows)
rad()

def testz():
 for lo,hi in [(.40,.60),(.60,.74),(.74,.82),(.82,.90),(.90,.927),(.927,.96)]:
  z=f(lo)+(f(hi)-f(lo))*v;h=f(.96)-z;r,d,e=bet(z)
  T=f(.676)+f(1.36)*h-f(1.9)*h**2 if lo>=.74 else 1
  rows=[]
  if lo>=.74:
   for dm,m in [(20,1.225),(25,1.244),(26,1.253),(27,1.262),(28,1.270),(29,1.2705),(30,1.2753),(31,1.2798),(32,1.284)]:
    a=min(f(.239),pw(f(m)/dm,1,2)[1]);M=f(m)
    rows += [z-a*T,(z-a*T)**2-(M-a*a)*(1-T*T)]

  if lo>=.74: rows += [f(.76)-T**3-f(.17)*(1-T*T)]
  if lo>=.82: rows += [f(.83)-T]
  if lo>=.927: rows += [f(.72)-T]
  if lo>=.90:
   q=f(1.01)*h
   rows += [f(.088)+q-f(.33)*f(.73)**2*T*(T-f(.18))**3/f(.55)**3]
  else: q=f(.36)*T**3-f(.088)
  print("cap",lo,min([(float(B(y)),j) for j,y in enumerate(rows)]+[(1,0)]))
  check(rows+[1])
  eta=f(.2)*r*(1-r)*(1-f(.4)*r**5)
  P=f(.30)*(1-r)-f(.88)*eta+f(2.4)*z*h-(lo<.74)*f(.04)
  C=f(2.4)-f(.284)*d*d-(lo<.60)*f(.033)
  rows=[q,P-f(1.225)*q,C,d-f(.7),f(2.18)-d]
  for kd,ca in ([ (.625,.027)] if lo>=.927 else [(.625,.012),(1.13,-.021)] if lo>=.82 else [(.625,-.062)]):
   for dq in [0,q]:
    S=f(ca)+f(.10)*(1-r)+f(kd)*(P-f(1.225)*dq)+f(.58 if lo>=.82 else .34)*dq
    for u in [f(.645),f(.848)]:
     for L in [-f(.20)*d-f(.05),d*(f(.181)+f(.18)*(1-r)+u*e)-(lo>=.60)*f(.027)]:
      rows.append(4*S*C-L**2)
  print("z",lo,min([float(B(y)) for y in rows]))
  check(rows)
testz()

Qm=f(.088)
def price(s,df,j,T):
 u=1/s; b=f(.262);th=b*T/(1-b*T*s)
 x0,x1=pw(u,91,50);y0,y1=pw(u,17,5)
 sh0,sh1=pw(f(1.18)*u,91,50)
 c4=(f(.65)**2-f(.57)**2)/f(1.82)
 P0=f(.429)/f(1.82)
 p=P0+f(.20954)*x0-f(.2604)*y1+df*u*u+(not j)*c4*(sh0-1)
 pp=P0+f(.20956)*x1-f(.26038)*y0+(not j)*c4*(sh1-1)
 A0=f(.0065)-f(.82)*pp-df*u*u+f(.06)*f(.623)**2*y0
 A1=A0-th*f(.623)**2*u**2*pw(u,2,5)[1]
 return p,A0,A1

Z0=f('.095')
def test(l,h,t,x,cost,Ts,coeff,lam,nu,nd,U,pp,A0,A1,case,bias):
 p=1-t*t; S=f('6.8')*(1-f('.5')*t**2)
 c=f('.33')*f('.73')**2/f('.55')**3
 g=0 if l==0 else c*(t-f('.18'))**3
 gp=0 if l==0 else 3*c*(t-f('.18'))**2
 Z=S if l==0 else t**3*S
 I=4*mu*t*(1 if not l else t**3)+(0 if not l else 2*nu*g*(t+(S/46 if lam else 0)))
 Q=case*(Qm-t*g)
 H=pp-f('.006')-nu*(Q+t*g)
 k1=(H+mu*t*t)*Z
 k2=(3*H-mu*t*t)*Z+(0 if not l else 2*nu*g*t*t*S)
 gamma=2*nu-(4*nu+nd-lam)**2/(4*(2+coeff)*nu)
 al=A0+(A1-A0)*(t-l)/(h-l)
 a=k1*t*t+k2*p+(-H-mu*(1-2*t*t+2*t*x)+gamma*Q+al-bias-U*f(.96)-cost)*Z+I*p**2
 b=k1*p+k2*t*t+(nu*gp*Z+I*t*t)*p
 d=t*(k2-k1+I*p)*p+(mu*t*t*(t-x)-nd*g*p/2+lam*Q*t/2)*Z
 corr=(mu*t*Ts)**2*p+lam**2*((f(.232)-2*Z0)*Q+p*Z0**2)
 return B(4*k2*(p*a*b-d**2)-Z**2*p*corr*b,90)
for lo,hi,xh,cost,Ts,coeff,lam in [(0,.65,1,-.062,1,2,0),(0,.45,.62,-.021,.83,2.6,0),(.45,.65,.62,.012,.83,2.6,0),(0,.65,.45,.027,.72,4,.75)]:
 cost,Ts,coeff,lam=map(f,[cost,Ts,coeff,lam])
 for l,h in ([(0,.18),(.18,hi)] if lo==0 else [(lo,hi)]):
  l,h=f(l),f(h)
  res=[]
  for idx in range(6):
   a,b=s0[idx:idx+2];j=idx>0;U=f(.027)*j
   slope=(ns[idx+1]-ns[idx])/(b-a)
   bias=f(2.2)*(b-a)**2/8
   for i in [idx,idx+1]:
    nu,nd=ns[i],s0[i]*slope
    assert 2*nu-(4*nu+nd)**2/(4*(2+coeff)*nu)>=(f(.34) if coeff==2 else f(.58))
    for df in map(f,[-.083478,-.075688]):
     p0,A0,A1=price(s0[i],df,j,h)
     if l: A0=price(s0[i],df,j,l)[2]
     for x in [f(.38),f(xh)]:
      for case in [0,1]:
       val=test(l,h,l+(h-l)*v,x,cost,Ts,coeff,lam,nu,nd,U,p0,A0,A1,case,bias)
       res.append(val)
       if val<=0:print('FAIL',idx,i,x,case,df,float(val));raise ArithmeticError
  print("slot",Ts,l,h,float(min(res)))
