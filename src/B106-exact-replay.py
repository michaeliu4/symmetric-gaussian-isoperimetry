import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
from functools import cache
@cache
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




x0=R('.00054')
c0,c1=R('.56418958354775'),R('.56418958354777')
D0,D1=R('.0742937409585'),R('.0742937409586')
p=R('.5497335779825')
B=R('.067319')
X=D0-x0
for a,u,v,w in [(3,'3.49','0','0')]:
 a,u,v,w=map(R,[a,u,v,w])
 g=B+u*t+v*t*t+w*t**3
 M=c1-B*t-a*t*t/2;L=p+B*(X-t)+a*(X**2-t*t)/2
 gp=S.diff(g,t)
 y=R('1.9999')-gp*M
 N=c1-L
 LL= -3*sum((2*(x0+t))**k/k for k in range(1,7))/c1
 W=(g+y)*(L**3*(R('.329')*y-3*g-LL)-3/c0*(N*L**2-N*N*L/2+N**3/3))+(1+g)*y*L**3
 for pp in [L,N,g,gp,y,g-y,W]:
  pp=S.expand(pp)
  print(S.degree(pp,t),float(bounds(pp,[t],[S.degree(pp,t)],[(0,D1-x0)])))
 print('margin', float(S.integrate(g,(t,0,X))+R('1.5')*x0*x0+p-c1))

B=R('.06732')
f=(R('.2')+R('2.658')*B*x**2)**2-B*(x**2+x)
for l,r in [(0,'.6'),('.6','.89')]:print('T129',l,float(bounds(f,[x],[4],[(l,r)])))
# G126 II pressure extension
v=4*x*x/(1+x*x)**2;w=2*x*(1-x*x)/(1+x*x)**2; F=b*(1-x*x)/(1+x*x)
Dy=lambda f:S.cancel((1-x**4)*S.diff(f,x)/(4*x))
A=F*v**2*(-R('.5')+R('.77')*v)+R('.05')*v**5
Bp=(1-v)*(F/2-R('1.5'))+R('.10')+R('.6')*v**4
L1=lambda f:-v**2*(1-v)*Dy(Dy(f))+w**2*(4*v-3)*Dy(f)
L2=lambda f:w*(2*v-1)*Dy(f)+2*w*(1-v)*f
L3=lambda f:(1-v)*f
L0=lambda f:Dy(f)+f
DD=[L1(F)+L0(A),L2(F-R('1.5')),L3(F-R('1.5'))+L0(Bp)]
EE=[L1(A),L2(A),L3(A)+L1(Bp),L2(Bp),L3(Bp)]
clear=lambda f:S.cancel((1+x**2)**16*f)
res=sum(clear(f)*(6*t)**(2-i) for i,f in enumerate(DD))+B**2*sum(clear(f)*(6*t)**(4-i) for i,f in enumerate(EE))
for u in [R('1.414213562373095'),R('1.414213562373096')]:
 print('G126 extended II',u,[float(bounds(res.subs(b,u),[t,x],[4,32],[(0,1),(R(i,5),R(i+1,5))])) for i in range(5)])
s=t;p=1+t*t;B=R('.06732')
def poly(y):return sum(R(z)*s**i for i,z in enumerate(y.split()))
Q0=poly("1.4143 .382 2.244 9.57 -6.048 9.310 -1.065 1.668 .001")
Q1=poly("1.4143 .001 5.210 -.733 4.303 3.643 -.478 1.736 .001")
Q=Q0+x*(Q1-Q0)
T=p*S.diff(Q,s)-8*s*Q
J=p*S.diff(T,s)-10*s*T
D=Q-R('1.5')*p**4
H=p**3*(s*Q+T)-x*x*(2*s*s*T+s**3*J)+x*b*s*p*((s*s-1)*T+2*s*D)+b*b*s*p*p*D
for l,r in [(0,'.5'),('.5','.75'),('.75','1'),('1','1.25'),('1.25','1.5'),('1.5','1.75'),('1.75','2'),(2,None)]:print('R',l,bounds(H,[s,x,b],[15,3,2],[(l,r),(0,1),(0,B)]))

# new profile
lows=[('.85','-.379','.17'),('.62','-.355','.16'),('.4','-.305','.13'),('.2','-.22','.09'),('0','-.08','.03')]
highs=[('1.05','-.485','.665'),('1.18','-.465','.665'),('1.4','-.455','.665'),('1.65','-.45','.665'),('2','-.285','.61'),('2.5','-.22','.61'),('3','-.14','.60'),('4','-.10','.60'),('5','-.06','.60'),(None,'0','.60')]
def pieces():
 for rows,rev in [(lows,1),(highs,0)]:
  l=R(1);h0=R('1.15');f0=R('.67');P0=R('.1264')
  for r,d,w in rows:
   if r!=None:r=R(r)
   d=R(d);w=R(w)
   h=h0+d*(s-l);f=f0+w*(s-l);P=P0+(d*d+w*w)*(s-l)+d*d*R('.0475')*(s*s-l*l)
   yield (r,l,h,f,P) if rev else (l,r,h,f,P)
   if r!=None:h0=h.subs(s,r);f0=f.subs(s,r);P0=P.subs(s,r);l=r
def low(pol,l,r):
 p0=S.cancel(pol)
 return float(bounds(p0,[s],[S.degree(p0,s)],[(l,r)]))
for l,r,h,f,P in pieces():
 H=h*h-f*f+s*P
 if l>=R('1.65'):
  w=1-B*(s if l<4 else 4)
  V=p**4*(4+(1-s*s)*H)
  N0=V-4*Q0-R('.36')*B**2*p**4;N1=w*(V-4*Q1)-B*s*s*p**4*(R('1.017')*s*h*h+w*P)-R('.36')*B**2*p**4*w
  print('high',l,low(N0,l,r),low(N1,l,r))
 if l<R('.8'):
  r=min(r,R('.8'))
  v=s*s/p
  A0=R('1.1')/p**2*(-R('.5')+R('.77')*v)+R('.05')*v**3/p**2
  B0=(1-v)*(R('.708')-R('.19')*s*s-R('1.5'))+R('.10')+R('.6')*v**4
  M=R('1.076')*s*h*h+P;U=(1-s*s)*H+4
  N1=p**9*(16*(-A0)*(-4*B0)-M**2)
  print('low',l,float(P.subs(s,l)),low(p*U**2-32,l,r),low(N1,l,r))
def test(Z,res,r0):
 Z,res,r0=map(R,[Z,res,r0])
 r=S.Symbol('r');tt=R('.35')/Z
 m=list(map(R,['.20','.20','.30','.50','.65','.65','.60']))
 j=list(map(R,['.019','.04','.08','.15','0']))
 e=4*Z**2*sum(z*r**(4-i) for i,z in enumerate(j))+4*Z**4*sum(z*r**(6-i) for i,z in enumerate(m))
 lin=e.subs(r,r0)+S.diff(e,r).subs(r,r0)*(r-r0)
 Q=S.expand(lin+(r-r0)**2*(e-lin).subs(r,tt)/(tt-r0)**2)
 print(Q.evalf(15))
 J1,K1,L1=S.Poly(Q,r).all_coeffs()
 assert (-K1*tt-2*L1)>0 and K1<0
 d=s-1;Fl=1-d/2;Fu=Fl+d**2/8+d**3/16
 for l,r,h,f,P in pieces():
  if l>=R('1.2') or r<=R('.8'):continue
  l=max(l,R('.8'));r=min(r,R('1.2'))
  D=(1-s*s)*(h*h-f*f+s*P)-4*(Fu-1)
  A=Fl*(3*s**4/p**2-10*s**6/(3*p**3))-J1-Z**2*R('1.017')/R('.97')*s**4*h**2
  Y=4*s**3*(1-Fl)/p**2+s**2*(R('1.017')*s*h**2+P)+K1
  D1=-res-L1+D/Z**2+(6-2*Fu)/p
  mins=lambda q:min(low(S.cancel(q),l+i*(r-l)/8,l+(i+1)*(r-l)/8) for i in range(8))
  print('central',l,low(D/d**2 if l==1 or r==1 else D,l,r),mins(A*p**3),mins((4*A*D1-Y*Y)*p**4))
test('.06732','.10','2.3')

test('.0182','.35','2.3')

# S98k. Exact polynomial certificate. Python >=3.8, sympy.
from sympy.polys.rings import ring
from sympy import QQ
from math import comb
from fractions import Fraction as Q
from functools import lru_cache
R,x,z,t=ring("x,z,t",QQ)
def F(v):
 f=Q(v);return QQ(f.numerator,f.denominator)
U1=[[8636990075,-42763386,114037475,27745736,114869348,35657919],
[-7340834601,238851392,7156059,322091551,192257004,78737153],
[-1194561353,71970575,116799021,133584312,103377750,39139679],
[554715106,-40928218,-25671963,-14438206,-13722492,-17498781],
[-85844089,-78046148,-108309213,-98715961,-88398563,-46304559],
[-269023908,-72865892,-28640608,-132709748,-107340896,-46968977],
[-134171432,-50741528,-2232743,-121135707,-96951682,-30533537],
[-90382977,-22672046,-38678694,-77279311,-67944400,-11541868],
[-59936436,-3166681,-29518888,-32254031,-30505471,-1608280],
[-15502470,1619328,-4940446,-6888634,-6897993,-336146]]
U2=[[19395544968,-10909447303,7959854428,-7860315380,6568802852,-6564081374],
[12577704439,-20000000000,14594719197,-14395565685,12061163475,-12061893363],
[14096884685,-15472459520,11188835831,-11111342444,9304281945,-9307706305],
[10507360672,-9959851766,7053104323,-7131315949,5951676284,-5958423006],
[5236075887,-5190810830,3562461003,-3704023001,3076155119,-3081599056],
[1903173804,-2092630372,1383929160,-1487455729,1227937647,-1225157140],
[509103315,-590878285,375777885,-419058469,343060037,-336960680],
[82629118,-91588433,55176467,-64781638,51522546,-48778979]]
def T(y,n):
 l=[R.one,2*y-1]
 for j in range(2,n+1):l.append(2*(2*y-1)*l[-1]-l[-2])
 return l

@lru_cache(None)
def B(n,i,a,b):
 assert 0<=i<=n
 return [sum(Q(comb(i,v)*comb(j,v),comb(n,v))*a**(i-v)*(b-a)**v
             for v in range(min(i,j)+1)) for j in range(n+1)]
def positive(label,Q0,n,m,p,a,b):
 C=[[[Q(0)]*(p+1) for j in range(m+1)] for i in range(n+1)]
 for (i,j,k),u in Q0.items():
  X=B(n,i,a,b)
  for ii in range(n+1):
   C[ii][j][k]+=X[ii]*Q(int(u.numerator),int(u.denominator))
 for i in range(n+1):
  for k in range(p+1):
   C0=[C[i][j][k] for j in range(m+1)]
   for j in range(m+1):
    C[i][j][k]=sum(C0[l]*B(m,l,Q(0),Q(1))[j] for l in range(j+1))
  for j in range(m+1):
   C0=C[i][j]
   C[i][j]=[sum(C0[l]*B(p,l,Q(0),Q(1))[k] for l in range(k+1)) for k in range(p+1)]
 minimum=min(v for a0 in C for b0 in a0 for v in b0)
 print(label,a,b,float(minimum))
 return minimum
 

def check(rows,a0,a1,ss):
 n=len(rows)-1; A=F(a0)+(F(a1)-F(a0))*z;b=F('.06732')*t
 X,Z,B0=T(x,n),T(z,2),T(t,1)
 U=sum(F(Q(u,10**10))*X[i]*Z[j//2]*B0[j%2] for i,row in enumerate(rows) for j,u in enumerate(row))
 if a0=='.35':U+=F('.000285')*t+F('.00125')*t*z
 D=U.diff(x);D2=D.diff(x)
 w=1-x;L=x*x+w*w; C=F('1.5')
 H=x*L**2*U+L**3*w*D+A**2*(-x**3*w**4*L*D2+(2*x**3*w**3*L-2*x*x*w**5)*D)+A*b*((x*x-w*w)*w*w*x*L*D+2*x*x*w**3*(U-C))+b*b*w*w*x*L*(U-C)
 print('alpha',a0,a1)
 for i in range(4):
  assert positive('R',H,n+7,4,3,Q(i,4),Q(i+1,4))>0
 assert positive('initial',U-F('1.414214')+F('.75')*b*b,n,2,2,Q(0),Q(0))>0
 
 h=F('1.15')*w;f=F('.67')*w;p=F('.1264')*w*w
 nodes=[('.8','.85','-.355','.16'),('.85','1','-.379','.17'),('1','1.05','-.485','.665'),('1.05','1.18','-.465','.665'),('1.18','1.40','-.455','.665'),('1.4','1.65','-.45','.665')]
 for l,r,v,g in nodes[1::-1]+nodes[2:]:
  if l=='1':h=F('1.15')*w;f=F('.67')*w;p=F('.1264')*w*w
  low=Q(l)<1
  t0=F(r if low else l);t1=F(l if low else r)
  d=F(v);u=F(g)
  H=h+d*(x-t0*w);D=f+u*(x-t0*w);P=p+(d*d+u*u)*(x-t0*w)*w+d*d*F('.0475')*(x*x-t0*t0*w*w)
  h=h+d*(t1-t0)*w;f=f+u*(t1-t0)*w;p=p+((d*d+u*u)*(t1-t0)+d*d*F('.0475')*(t1*t1-t0*t0))*w*w
  if a0=='0':
   if Q(r)<Q('1.2'):continue
   if Q(l)<Q('1.2'):l='1.2'
  E=w-b*A*x
  W=(w*w-x*x)*E*(H*H*w-D*D*w+x*P)-4*(U-1)*w**5*E-b*A*x*x*(F('1.017')*x*H*H*w+P*w*E)
  weak=W-F('.10')*b*b*w**5*E
  narrow=(W-F('.35')*b*b*w**5*E).compose(t,F('.0182')/F('.06732')*t)
  l=Q(l)/(1+Q(l));r=Q(r)/(1+Q(r))
  for tag,poly in [('Xi-weak',weak),('Xi-sharp',narrow)]:
   if positive(tag,poly,n+6,3,3,l,r)>0:continue
   for z0 in [F(0),F('.5')]:
    for t0 in [F(0),F('.5')]:
     assert positive(tag+' split',poly.compose(z,z/2+z0).compose(t,t/2+t0),n+6,3,3,l,r)>0
check(U1,'.35','1',[])
check(U2,'0','.35',[])