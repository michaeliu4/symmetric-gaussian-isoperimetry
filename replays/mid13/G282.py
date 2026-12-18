from fractions import Fraction as f
from math import factorial,isqrt
from functools import reduce
def rt(x,up):
 d=10**20
 return f(isqrt(int(x*d*d))+int(up),d)
def M(i,p,up):
 if i>=2:return (i-1)*M(i-2,p,up)/(2*p)
 if i:return 1/(2*p)
 return rt(f(314159265358979+up,10**14)/p,up)/2
def mul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def add(*v):
 out=[0]*max(map(len,v))
 for a in v:
  for i,x in enumerate(a):out[i]+=x
 return out
def powp(v,n):return reduce(mul,[v]*n,[f(1)])
def Tay(v,n):return add(*(mul([f(1,factorial(i))],powp(v,i)) for i in range(n+1)))
def upper(x,d,j):
 b=f('.27842');q=1-(d if j==2 else b*x)
 p=(1+q+2*b*x/3)/2
 T=mul(Tay([0,0,0,0,-x*x/18],2),Tay([0,-b,0,-x/3],8))
 V=mul(T,[0,0,0,q/3,q*x/18] if j==3 else [0,0,f(1,2),x/3,x*x/18])
 return sum(v*M(i,p,int(v>=0)) for i,v in enumerate(V))
from math import comb
def bern(P,a,b):
 n=len(P)-1
 V=add(*(mul([v],powp([a,b-a],i)) for i,v in enumerate(P)))
 return min(sum(V[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))
def lower(a,H,k):
 b=f('.28194');p=f(5,4)
 def m(i,u=0):return M(i+k,p,u)/M(k,p,1-u)
 A=[(p-1)*m(2)-b*m(1,1),
 b*m(2)/6-m(3,1)/3+m(1)*(f(2,3) if k==2 else f(1,6)),
 -b*m(3,1)/36-m(4,1)/12-m(2,1)*(f(1,6) if k==2 else f(7,120)),
 -m(5,1)/108,-m(6,1)/2592]
 return bern(add(mul([M(k,p,0)/({2:2,3:3,5:6}[k])],mul(Tay(A,3),powp([1,-b],{2:0,3:1,5:2}[k]))),[0,f('.095')] if k==3 else [0]),a,H if k==5 else f('.27717'))
def radial(z,U,V,m,y,a,b):
 d=[1,0,-1];v=[1,0,1];h=add(mul([z],d),[0,2]);X=add(mul([U],d),v);Y=add(mul([V],d),v)
 P=mul([m],mul(powp(v,5),mul(powp(X,2),powp(Y,2))))
 for k in range(5):
  i=k+1
  u=U if k%2==0 else V
  c=(-y)**k/factorial(k)*[f('1.253315'),1,f('1.253315'),2,3*f('1.253315')][k]/(2*u**(i+2))
  L=add(*(mul([2*(j+1) if j<i else i],mul(powp(mul([u],d),i-j),powp(v,j))) for j in range(i+1)))
  P=add(P,mul([-c],mul(mul(mul(h,d),powp(v,5-i)),mul(L,powp(Y if u==U else X,2)))))
 return bern(P,a,b)
for x,y,B in [('.1983','.262','.074')]:
 print('F,G,lambda transport',*[float(i) for i in [upper(f(x),f(B),3),upper(f(x),f(B),2),lower(f(x),f(y),5),lower(f(x),f(y),2),lower(f(x),f(y),3)]])
print('radial',*[float(radial(f('.973'),f('1.3877'),f('1.3947'),f('.134'),f('.240'),f(i,5),f(j,5))) for i,j in [(0,1),(1,2),(2,5)]])
b,P,t,A,g,D,rho,tau,Q,q0=map(f,'.27842 .28194 .973 .055 .025 .00154 1 .8 1.40 .134'.split())
for row in ['.674 .169 .0966 .074 .134 .937 .394 3.26 5.98 .39']:
 N,G,F,B,d,m,v,C,w,l=map(f,row.split())
 U=C/(2*w)
 r=f(1,2)
 xi=f('.4202')*d;h=P*f('.64')/(4*w*U)+P**2*q0/xi
 j=2*N**2-(2*N-1)**2/f('1.65');z=(h+P*v*N)**2/(4*r)
 M1=U+(U*tau+g/b**2)*D
 AA=A
 J=(N-1)*AA+U*P**2*(w*N*N-1-tau)+P**2*G/xi+h*t+z-g
 al=(1-r)*AA*m*m+U*b*b*(w*j-Q)+2*z-g*(2+rho)*t*t
 be=2*r*B*t+2*h+P*v*(2*N-1)+2*g*(1+rho)*t
 ep=r*(2-B)-g*rho
 print('price',*[float(i) for i in [xi,h,j,z,M1,J,al,be,ep,al-be**2/(4*ep),xi*M1/d,xi*J/d,xi*(M1+l*J)/d]])

l,U=f('.27842'),f('.28194')
def neg(A):return [-a for a in A]
def times(A,v):return [a*v for a in A]
# x variable z=1-sqrt(1-la/6); a=6z(2-z)/l
a=[0,12/l,-6/l]; T=[1,-1]; Q=add([1],times(a,-l))
# w^j terms in Tay2 Tay8 times (w^3/3+a w^4/18)
t=[]
for i in range(3):
 for j in range(9):
  for k in range(j+1):
   for e in range(2):
    r=2*i+k+e; s=4*i+j+2*k+3+e
    c=(-1)**(i+j)*l**(j-k)*f(comb(j,k),factorial(i)*factorial(j)*18**i*3**k*[3,18][e])
    t.append(times(mul(powp(a,r),powp(T,36-s)),c*M(s,f(1),int(c>0))))
P=mul(Q,add(*t))
line=add([f('.11408')+l*f('.1643')-f('.0475')*f('.27717')],times(a,-f('.0475')))
price=add(times(mul(mul(line,add([1],times(a,-U))),powp(T,37)),f('.4202')),times(P,-2*U))
low=1-rt(1-l*f('.1983')/6,1);high=1-rt(1-l*f('.262')/6,0)
print(len(price)-1,float(low),float(high),float(bern(price,low,high)))