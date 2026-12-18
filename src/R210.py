from sympy.polys.rings import ring
from sympy import QQ
from math import comb
R,u,v=ring('u,v',QQ)
def f(s):
 s=str(s)
 return QQ(int(s.replace('.','')),10**len(s.partition('.')[2]))
def B(p):
 p=R(p); c,p=p.clear_denoms()
 if not p:return 0
 n,j=p.degrees()
 w=[[0]*(j+1) for _ in range(n+1)]
 for (i,h),x in p.items():w[i][h]=int(x)
 def rise(a):
  m=len(a)
  return [sum(comb(m-1-l,k-l)*a[l] for l in range(k+1)) for k in range(m)]
 w=[rise(a) for a in w]
 col=[rise(a) for a in zip(*w)]
 return min(QQ(col[h][i],c*comb(j,h)*comb(n,i)) for i in range(n+1) for h in range(j+1))
def bet(z):
 b=(z-f('.25'))/f('.71')
 r=b**2*(1+(1-b)*(f('.18')+f('.40')*b+f('.30')*b**4))
 d=(f('2.36')*b+f('.66')*b**2-f('1.6')*b**3+f('1.8')*b**5-f('2.1')*b**6)/f('.71')
 e=f('.20')*(2*r-1+f('.4')*r**5*(6-7*r))
 return r,d,e
mu=f('.04675');nu=f('1.225');M=f('1.345')
def bound(z,first):
 h=z-f('.53' if first else '.82')
 return f('.96457')-f('.25582')*h-f('.51693')*h**2-f('.25747')*h**3 if first else f('.82650')-f('.68645')*h-f('1.03283')*h**2-f('1.25918')*h**3
def test0():
 for a,b in [('.40','.53'),('.53','.65'),('.65','.82'),('.82','.96')]:
  z=f(a)+(f(b)-f(a))*u
  T=bound(z,f(a)<f('.65'));A=f('.239' if f(a)<f('.65') else '.216')
  bb=[B(p) for p in [T-f('.705'),1-T, z-A*T,(z-A*T)**2-(M-A*A)*(1-T*T)]]
  print("T",a,list(map(float,bb))); assert min(bb)>0
 for lo,hi,go,ramp,T0 in [(".40",".76",".211",".034",1),(".76",".92",".211","0",0),(".92",".96",".235",0,0)]:
  z=f(lo)+(f(hi)-f(lo))*u
  r,d,e=bet(z)
  T=1 if T0 else bound(z,False)
  C=f("2.367")-f(".183")*d*d
  for Q in [0,f(".36")*T**3-f(".13")]:
   J=(f(".3043")-f(".1292")*r)*(1-r)+f("2.4")*z*(f(".96")-z)-f(ramp)-nu*Q
   ss=f(go)-f(".216")*r+f(".55")*J
   bb=[B(J)]
   for uu in [0,f(".646")]:
    for L in [d*(f("-.19402")+uu*e)-f(".0194"),d*(f(".12554")+f(".096")*(1-r)+uu*e)]:
     bb.append(B(4*ss*C-L**2))
   print(lo,hi,[float(c) for c in bb]); assert min(bb)>=0

def support():
 for lo,hi,eh in [('.40','.65',0),('.65','.74',1),('.74','.85',2),('.85','.90',3),('.90','.96',3)]:
  z=f(lo)+(f(hi)-f(lo))*u; r,d,e=bet(z)
  E=[0,f('.04'),f('.40')*r-f('.184'),f('.146')][eh]
  bb=[B(p) for p in [E,E-e,e+f('.20'),d-f('.70'),f('1.84' if eh==0 else '2.18')-d]]
  print(lo,list(map(float,bb))); assert min(bb)>=0
support()

test0()
def testlo():
 for l,h in [(0,f('.18')),(f('.18'),f('.68'))]:
  t=l+(h-l)*u; p=1-t*t; S=f('6.8')*(1-f('.5')*t**2)
  c=f('.33')*f('.73')**2/f('.55')**3
  g=0 if l==0 else c*(t-f('.18'))**3
  gp=0 if l==0 else 3*c*(t-f('.18'))**2
  for x,coef,arm in [(f('.38'),1,f('.212')),(1,1,f('.212')),(f('.38'),f('1.13'),f('.236')),(f('.51'),f('1.13'),f('.236'))]:
   E=2*mu*t
   F=(t**2 if g!=0 else 1)
   Z=F*S
   I=4*mu*t*F+(0 if l==0 else 2*nu*g)
   for case in [0,1]:
    Q=case*(f('.13')-t*g)
    H=f('.2357')-f('.006')-nu*(Q+t*g)
    k1=(H+mu*t*t)*Z
    k2=(3*H-mu*t*t)*Z+(0 if l==0 else 2*nu*g*t*S)
    aa=k1*t*t+k2*p-H*Z-mu*(1-2*t*t+2*t*x)*Z+coef*nu*Q*Z-arm*Z+I*p**2
    b=k1*p+k2*t*t+(nu*gp*Z+I*t*t)*p
    d=t*(k2-k1+I*p)*p+E*t*(t-x)*Z/2
    det=aa*b*p-d*d
    m=B(det); assert m>0
    print(float(l),float(x),case,float(m))
testlo()
def test1(lo,hi,cut,emax,arm):
 z=f(lo)+u*(f(hi)-f(lo)); first=f(lo)<f('.65')
 G=f('.295' if first else '.375')
 r,d,e=bet(z)
 T=bound(z,first)
 X=T**3+f('.164')*(1-T**2)
 tmin=f(['.68','.73','.83','.953'][arm])
 tmax=T if cut else f(['.73','.83','.953'][arm])
 t=tmin+(tmax-tmin)*v
 p=1-t*t
 if arm==0:
  h=f('.33')*f('.73')**2/f('.55')**3
  g=h*(t-f('.18'))**3;gp=3*h*(t-f('.18'))**2
 elif arm==1:
  c=f('.33')+f('.30')*(t-f('.73'))
  g=t*t*c;gp=2*t*c+f('.30')*t*t
 else:
  g=f('.36')*t*t;gp=f('.72')*t
 m=f('1.23')-f('3.60')*(z-f('.55'))**2; h=1-t
 Z=t*t*f('6.8')*(1-f('.50')*t*t)
 V=4*mu*t**3+2*nu*g
 lam=m*Z+2*V*h
 E=2*mu*t
 ramp=arm!=3 and f(lo)<f('.74')
 H0=f('.2357')*r+f('.54')*(1-r)-f('.1292')*r*(1-r)+f('2.4')*z*(f('.96')-z)-f('.006')-(f('.04') if ramp else 0)
 A=-(f('.164')+f('.076')*t)*r-(f('.00389') if ramp else 0)
 C=f('2.4')-f('.188')*d*d-(f('.033') if first else 0)
 L=d*(f('.137')-f('.060')*t+f('.103')*(1-r)+f('.646')*emax(r))
 rows=[]
 for Q in [0,f('.36')*T**3-t*g]:
  H=H0-nu*(Q+t*g)
  k=(3*H-mu*t*t)*t+2*nu*g
  W=H+mu*t*t+nu*gp
  dd=(A-H-mu*(1-2*t*t)+nu*gp*t*t+nu*Q+G*z)*Z+lam-V*h*h
  init=(4*C*dd-(G+L)**2*Z)*Z*k*W
  for a in [f('.14'),f('.239')]:
   vv=G*(z-t*a)+E*(X-t**3)
   b=G*G*(M-f('.40')*a+f('.04'))+E*E*(X-t**3)*(1-f('.50')*t*t)+2*E*G*a*p
   U=(G*a+E*t*t+2*nu*gp*t)*Z+lam*t
   ps=init-C*(k*U**2+W*t*Z*Z*(b+2*m*vv+m*m*p))
   m0=B(ps); assert m0>f(".33"); rows.append(float(m0))
 print(lo,hi,arm,cut,rows,ps.degrees(),flush=True)
 return min(rows)

def cases():
 for lo,hi,es,arms in [('.40','.65',0,[0,0]),('.40','.572',0,[None,None,0,1]),('.572','.65',0,[None,None,1]),('.65','.74',1,[0,0,1]),('.74','.85',2,[0]),('.74','.815',2,[None,0,1]),('.815','.85',2,[None,1]),('.85','.96',3,[0]),('.85','.938',3,[None,1])]:
  ft=[lambda r:0,lambda r:f('.04'),lambda r:f('.40')*r-f('.184'),lambda r:f('.146')][es]
  for arm,cut in enumerate(arms):
   if cut==None:continue
   test1(lo,hi,cut,ft,arm)
cases()
