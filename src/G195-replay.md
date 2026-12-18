from math import isqrt
from fractions import Fraction as F
R=lambda x:F(str(x))
M=10**10
def up(x): return F(-((-M*x)//1),M)
def dn(x): return F((M*x)//1,M)
def su(x): return F(1+isqrt(int(x*M*M)),M)
def sl(x): return F(isqrt(int(x*M*M)),M)

def test(L,T,left,right,verb=False):
 K=min(right*L/R(.006),T)
 H=up(L+su(L*T/R(.9516)))
 U=R(.2401)-left
 Q=R(.9516)-R(.0484)*L
 sd=up(R(.22)*(su(L)+su(T/R(.9516)))/sl(2))
 m=sl(Q-sd*sd)
 W=up(R(1.96)+7*R(.0484)*(H+1-m+R(.0484)*L/R(1.97))+22*R(.62)*R(.0484)*K)
 gb=su(W*U*L)
 G=R(.22)*gb
 assert 28-R(.05)/R(.00576)+R(8.8)*R(.0484)*H/16<R(19.34)
 dx=su(R(19.34)*(R(.2401)+R(1.584)*right)*L)
 fmin=R(.98)*m-dx
 fmax=R(.223607)*su(R(.98))+R(.22)*dx
 bx=up(fmax/m)
 n=up((R(2.611)*K+R(.88)*H)/R(1.725))
 nx=up((F(4,3)*K+R(.22)*H)/R(1.725))
 fs=up(su(nx)+bx*sd/R(.22))
 ft=su(fmax*fmax+R(.0484)*fs*fs)
 z=up(((ft+su(ft*ft+4*G))/2)**2)
 P=1-z/Q
 a=dn(1-(sd/m)**2/P);b=up(sd/m/P)
 assert P>0 and a>0
 l=R(.480)
 for i in range(5):
  r=up((b+su(b*b+a*(n/l**2+1/P-1)))/a)
  l=max(l,dn((fmin-fs*r-gb/R(.20)/l)/(1+r*r)))
 assert l>z
 need=dn((1-R(.22)*R(.224))*sl((l-z)/(1-R(.04)*l*(1+Q))))
 C=up((su(z)+fmax*z/R(.846)+R(.22)*fs*su(z/R(.846)))/m)
 ap=R(.22)*su(n)+su(z)*C
 v=up(su(2)*(ap+sd/2))
 sy=R(.22)*su(n)+C*v
 c=up((G+R(.22)*fs)/(1-R(.22)*fmax));assert R(.22)*fmax<1
 ey=up(sy**2+((R(.22)*c+sd*sy)/m)**2)
 V2=up(28*ey+R(1.89)*((su(ey)+sd)/m)**2+R(8.8)*R(.0484)*H)
 V1=W-R(.08)*l*l
 if V1>=R(2.584)**2*V2:
  bill=su(V1*U)+su(V2*(R(.2401)+R(2.584)*left))
 else:bill=su(V1*U)+su(V2*(R(.2401)+R(2.584)*right))
 if verb: print(*('%.8f'%float(a) for a in [left,right,z,r,l,V1,V2,need,bill,need-bill]))
 return need-bill
def run(L,T,N,verb=False):
 assert L/T<=R(.90) and (L/T)*(R(.24)+R(.19)*(L/T)+R(.15)*(L/T)**2)<T
 return min(test(L,T,R(.2401)*j/N,R(.2401)*(j+1)/N,verb) for j in range(N))
a=run(R(.0004),R(.0101),24,True)
print('min',float(a))
assert a>R(.002)
