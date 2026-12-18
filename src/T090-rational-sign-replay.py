# T90 exact sign replay. Python 3.9+, standard library only.
# Columns n, lower pressure, min eta, min v, min A, min E, min -Delta where needed.
# All asserted comparisons use rational arithmetic; only final display uses floats.
from fractions import Fraction as Q
from math import comb as C, gcd, factorial
def val(s):return Q(str(s))
def mul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  if x:
   for j,y in enumerate(b):r[i+j]+=x*y
 return r
class P:
 def __init__(self,a,d=1):
  if isinstance(a,list):
   while len(a)>1 and a[-1]==0:a.pop()
   c=gcd(d,*a)
   self.a=[x//c for x in a] if c!=1 else a
   self.d=d//c
  else:
   a=val(a)/d; self.a=[a.numerator];self.d=a.denominator
 def __mul__(self,o):
  if not isinstance(o,P):o=P(o)
  return P(mul(self.a,o.a),self.d*o.d)
 __rmul__=__mul__
 def __truediv__(self,o):return self*(1/val(o))
 def __neg__(self):return P([-x for x in self.a],self.d)
 def __add__(self,o):
  if not isinstance(o,P):o=P(o)
  k=gcd(self.d,o.d)
  v=o.d//k;w=self.d//k
  a=[x*v for x in self.a]+[0]*max(0,len(o.a)-len(self.a))
  for i,y in enumerate(o.a):a[i]+=w*y
  return P(a,self.d*v)
 __radd__=__add__
 def __sub__(self,o):return self+(-o)
 def __rsub__(self,o):return (-self)+o
 def __pow__(self,i):
  if not i:return P(1)
  if i==1:return self
  q=self**(i//2)
  return q*q*self if i%2 else q*q
 def diff(self):return P([j*x for j,x in enumerate(self.a)][1:] or [0],self.d)
 def integ(self):
  L=factorial(len(self.a))
  return P([0]+[x*(L//(j+1)) for j,x in enumerate(self.a)],self.d*L)
 def ev(self,x):
  c=0
  for y in self.a[::-1]: c=c*x+y
  return c/self.d
 def bern(self,l,w,N):
  assert len(self.a)<=N+1,(len(self.a),N)
  x0=(l*10000); h=(w-l)*10000
  assert x0.denominator==h.denominator==1
  x0=int(x0);h=int(h)
  # p(l+x(w-l))/(1+T)^0 -> (1+T)^N p((l+wT)/(1+T))
  # compute power then Bernstein with common denominator N!
  c=factorial(N)
  m=len(self.a)-1
  out=[0]*(N+1)
  for i,a in enumerate(self.a):
   ai=a*10000**(m-i)
   for j in range(i+1):out[j]+=ai*C(i,j)*x0**(i-j)
  for j in range(m+1):out[j]*=h**j*(c//C(N,j))
  return [sum(out[j]*C(i,j) for j in range(min(i,m)+1)) for i in range(N+1)],self.d*c*10000**m
r=P([0,1]);t=r*r;D=(r+2)/3;J=D**13
def wr(f):
 x=sum([D**(12-i)*(r-val(2.5))**i*y for i,y in enumerate(f)])/10**10
 z=D*x.diff()-4*x
 if len(f)<=11:
  y=sum([D**(11-i)*(r-val(2.5))**i*v for i,v in enumerate(f)])/10**10
  y1=D*y.diff()-Q(11,3)*y
  return D*x,z,D*y1.diff()-4*y1
 return D*x,z
def angular(a,h):
 out=[]
 for i in range(4):
  out.append(sum(a[j]*sum(C(j,m)*h**(j-m)*r**m*C(3-j,i-m) for m in range(min(i,j)+1) if 0<=i-m<=3-j) for j in range(4)))
 return out
def cert(pol,h,l,w,N):
 v=[f.bern(l,w,N) for f in angular(pol,h)]
 f,g=(J*t).bern(l,w,N)
 lcm=1
 for u,d in v:lcm*=d//gcd(d,lcm)
 va=[[x*(lcm//d) for x in u] for u,d in v]
 aa=ee=dd=10**100
 for i,(A,B,C0,E) in enumerate(zip(*va)):
  aa=min(aa,Q(A*g,f[i]*lcm)); ee=min(ee,Q(E*g,f[i]*lcm))
  if B<0 or C0<0:
   z=B*B*C0*C0-4*A*C0**3-4*B**3*E+18*A*B*C0*E-27*A*A*E*E
   dd=min(dd,Q(-z*g**4,(f[i]*lcm)**4))
 return aa,ee,dd
def minr(a,b,l,w,N):
 v,dd=a.bern(l,w,N);w0,d0=b.bern(l,w,N)
 return min(Q(x*d0,y*dd) for x,y in zip(v,w0))
def polys(n,c,v,e,b0,b1,k,la,wt,h,Ymid,Tmid):
 d=n-1; y=Ymid
 D0,T0=Tmid
 z=[D0,-y*D0]
 for i in range(2,20):z.append((-y*z[-1]-z[-2])/i)
 G=sum((r-y)**i*zz for i,zz in enumerate(z))
 R0=val(1.44157);W=val(.353786367)
 I=(G*r**d).integ()
 T=T0-I+I.ev(y)+Q(1,10**9)
 L=G*r**n;LL=G*r**(n-1)
 Y0,Yp=wr(c);Eta,Ep=wr(e);V,Vp,Vpp=wr(v)
 delta=(b1-b0)**2/4;eps=Q(1,10**6)
 for b in (b0,b1):
  Y=Y0-J*k*(b-b0)
  def M0(f,fp):return t*(f-r*fp),-b*t*f,(t-n)*f+r*fp
  A,B,C1=M0(Y,Yp); Ae,Be,Ce=M0(Eta,Ep)
  for er in (1,-1):
   g=G+Q(er*2,10**16);L=g*r**n;LL=g*r**(n-1)
   Z=(R0-b+la)*W+(b-la)*T
   for K in (0,Q(1,2*d)):
    q0=(1-2*K)/(d-1) if K else Q(1,d-1)
    a0=A+2*Ae-b*K*t*t*Eta+t*J*(L-eps)+t*L*(b*V+wt*J*(t-d))
    a1=B+2*Be-Ae+K*t*t*Eta-t*J*(Z+k*delta)+t*L*((q0*(b*b-delta)-1)*V+Vpp+wt*d*b*J/2)+t*LL*(d-1-t)*Vp
    a2=C1+2*Ce-Be+K*b*t*Eta+t*L*(-2*b*q0*V-wt*J)+t*LL*b*Vp
    a3=-Ce-K*t*Eta+t*L*q0*V-L*Vpp+LL*Vp
    yield [a0,a1,a2,a3]
def cells(h,rmax):
 for y in [val(1.5)]+list(map(val,range(2,10))):
  for a,b in ((-.5,0),(0,.5)) if y<=4 else ((-.5,.5),):
   l=max(h,y+val(a),val(1.375) if y==val(1.5) else val(1.5))
   w=min(rmax,y+val(b),val(1.5) if y==val(1.5) else 10)
   if w>l:yield y,l,w
def ec(y,n):
 al=val({5:'.265961520267621785',6:'.125',7:'.053192304053524357'}[n])
 a=b=Q(0); v=al
 for i in range(201):
  a+=v;b+=v/(n+2*i);v*=-y*y/(2*i+2)
 return Q(round(a*10**18),10**18),Q(round((1-b*y**n)*10**18),10**18)
def check(row,co,N=48):
 n,b0,b1,h,rmax=row
 b0,b1,h,rmax=map(val,(b0,b1,h,rmax)); c=co[:13];v=co[13:19];e=co[19:32]
 k,la,wt=[Q(x,10**10) for x in co[32:]]
 E0=wr(e)[0];V0=wr(v)[0]
 A=E=DD=X=Z=1e100
 for y,l,w in cells(h,rmax):
  X=min(X,minr(E0,J,l,w,N));Z=min(Z,minr(V0,J,l,w,N))
  for pol in polys(n,c,v,e,b0,b1,k,la,wt,h,y,ec(y,n)):
   a0,e0,d0=cert(pol,h,l,w,N)
   A=min(A,a0);E=min(E,e0);DD=min(DD,d0)
 bounds=[[.001660,.001660,9.1e-9],[.000422,.000421,5.27e-10],[.0000873,.0000869,1.25e-10],[.000765,.000765,6.6e-9],[.001327,.001327,4.95e-9],[.000892,.000892,6.9e-9],[.001155,.001154,2.29e-8],[.002687,.002680,1.70e-7]]
 assert all(x>val(y) for x,y in zip([X,Z,A,E,DD],[.0000099,.0000099]+bounds[idx]))
 print(n,float(b0),*map(float,[X,Z,A,E,DD]))
for idx,(row,co) in enumerate(zip([[5,0.646,0.672,1.75,8],[5,0.672,0.695,1.675,7],[5,0.695,0.712,1.6,7],[5,0.712,0.73,1.5,6.5],[5,0.73,0.774,1.38,6],[6,0.632,0.687,1.68,9],[6,0.687,0.756,1.38,7],[7,0.62,0.708,1.57,9]],[[1136134359,4773142508,-3677403470,-6612427823,8750541861,3223738293,-8446908823,-688833777,5151279257,920051842,-4706456816,2645005760,-478402348,28255990,340532871,1098826810,110847320,-970887882,254844166,60554487,406253367,755420953,-115395779,-1723806940,-1616403104,2112473422,4773975698,-765318950,-14613416185,17928089830,-8330496800,1399349273,1119523769,1708546846,0],[609886300,5117957312,-2947070379,-8215466064,8708936515,3441329153,-6788970329,-674944359,2195297667,3106436345,-4986631354,2495213317,-452086520,9873490,206888516,1215147049,533579251,-885180001,552167749,15485254,215921526,832108594,-55167902,-3085667537,1074154228,4216709958,-2283271080,-60001480,-8225619811,14102385643,-8306685764,1691643986,1488833206,495686127,25489491],[426991096,5177048923,-2641628802,-7409702091,6211605709,3183283118,-3320589298,-575036436,-1136184882,3065133692,-1890107362,500091155,-58831047,3374794,114486371,1149743597,572842161,-468746161,498888937,13537955,201911857,808272840,-205139077,-2968294489,2005062413,3931547713,-4677189479,157590947,-1931722349,6371751871,-4624302030,1050430368,1395713931,255323646,37371964],[80757297,5512268692,-1933641438,-7996033653,2256759135,8405563550,-1229181707,-7072021491,1289212660,4358651774,-3044200091,841278622,-117173624,3289409,-116927187,1158108023,884052371,-4623352,-76301912,1930525,49175622,398547778,587389591,-954275170,-1543713047,1399271110,1693130735,-2437240581,-1263061131,5048266267,-3910843925,979641879,1187450093,-178800000,63184486],[147870524,5640855194,-1713953611,-6744903472,-843201554,5464525190,4050970733,-2818331603,-3692830080,343886835,1488746546,544217929,-542762204,7288544,-186781398,1225798583,1119258892,977735244,406754169,545973,13222906,133165433,462714521,302611866,-1216492108,-1617560624,899214187,1807581680,392985242,-809253526,-984507609,620157582,1206227329,261200000,51612782],[-153299295,5917613106,-627978231,-10186965518,7798554371,5618677349,-12097068970,5295320408,3186681536,-3768803337,745819500,332040110,-114770789,7660415,-154530658,835501366,6725977,-1326032361,689685949,4669119,135995196,1235185630,1977419392,-5823917267,-5299831261,17709149950,-8035354582,-4901849434,1058605227,4913217316,-3253979773,607163919,1482418318,769987009,43720368],[-795584470,6480118868,666925427,-9062503641,-2476348092,9538269482,3665164445,-8246158129,-1833909399,5242256438,-1287678026,-519419589,190092125,61442515,-511905104,986978893,407322970,-84233631,-208158813,551364,-21188843,253207444,1309390700,421295469,-3867094148,-1736325703,5782826394,845948357,-4877004935,2145916066,-51582902,-78710390,1204213305,81200000,73666384],[-995576016,6477479528,3323932678,-11453493237,-1959961232,12199200914,-2134320864,-7598046297,3546129094,3636102980,-4507924060,1868669229,-285144626,65072921,-506410760,979639125,292239711,-1086681865,397002571,2335393,-67591664,425066099,2707227851,-764848182,-8517411514,5748862540,7107154784,-6105735561,-5707890238,8889330257,-4006503287,628784944,1333630035,1193223269,52175381]])):
 check(row,co)