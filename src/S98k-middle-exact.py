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
 print(label,a,b,float(minimum),minimum>0,flush=True)
 assert minimum>0

def check(rows,a0,a1,ss):
 n=len(rows)-1; A=F(a0)+(F(a1)-F(a0))*z;b=F('.06454')*t
 X,Z,B0=T(x,n),T(z,2),T(t,1)
 U=sum(F(Q(u,10**10))*X[i]*Z[j//2]*B0[j%2] for i,row in enumerate(rows) for j,u in enumerate(row))
 D=U.diff(x);D2=D.diff(x)
 w=1-x;L=x*x+w*w; C=F('1.5')
 H=x*L**2*U+L**3*w*D+A**2*(-x**3*w**4*L*D2+(2*x**3*w**3*L-2*x*x*w**5)*D)+A*b*((x*x-w*w)*w*w*x*L*D+2*x*x*w**3*(U-C))+b*b*w*w*x*L*(U-C)
 print('alpha',a0,a1)
 for i in range(4):
  positive('R',H,n+7,4,3,Q(i,4),Q(i+1,4))
 positive('initial',U-F('1.414214')+F('.75')*b*b,n,2,2,Q(0),Q(0))
 mu,c=F('.35'),F('.455')
 for s0,s1 in zip(ss,ss[1:]):
  h=F('1.215')*w;k=F('.2692')*w*w
  def change(q,d):
   return d*(x-q*w), -d*d*((x-q*w)*w+F('.0445')*(x*x-q*q*w*w))
  if Q(s0)<Q(1):H0,K0=change(F(1),F('-.25'))
  elif Q(s0)<Q('1.03'):H0,K0=change(F(1),F('-.8'))
  else:
   h-=F('.024')*w
   k-=F('.64')*(F('.03')+F('.0445')*(F('1.03')**2-1))*w*w
   H0,K0=change(F("1.03"),F('-.4'))
  h+=H0;k+=K0
  P=mu**2*x*w+2*mu*c*w*w-k;E=w-b*A*x
  W=(w*w-x*x)*E*(w*h*h-c*c*w**3-x*k)+(F('.307')*b*b-4*(U-1))*w**5*E-b*A*x*x*(F('1.015')*x*h*h*w+P*w*E)
  positive('Xi',W,n+6,3,3,Q(s0)/(1+Q(s0)),Q(s1)/(1+Q(s1)))
check(U1,'.35','1',['.8','1','1.03','1.2','1.65'])
check(U2,'0','.35',['1.2','1.65'])
