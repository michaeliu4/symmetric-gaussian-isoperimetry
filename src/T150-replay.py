# T150, exact rational one-variable checks. Deterministic no quadrature.
from sympy import ring,QQ
from math import comb
R,s=ring('s',QQ);q=s*s
def d(x):return QQ(str(x))
def coeff(g,l,h,n=None):
 l=d(l);h=d(h) if h!=None else None
 n=n if n!=None else max(0,g.degree())
 row=[QQ(0)]*(n+1)
 for (i,),a in g.items():
  for j in range(i+1):row[j]+=a*comb(i,j)*l**(i-j)
 if h==None:return row
 v=[a*(h-l)**j/comb(n,j) for j,a in enumerate(row)]
 return [sum(v[k]*comb(i,k) for k in range(i+1)) for i in range(n+1)]
def cut(r):
 n=len(r)-1
 v=[sum(r[k]*comb(i,k) for k in range(i+1))/2**i for i in range(n+1)]
 w=[sum(r[-k-1]*comb(i,k) for k in range(i+1))/2**i for i in range(n+1)]
 return (v,w[::-1])
def check(positive,gates,depth=0):
 if min(positive)>=0 and any(min(g)>=0 for g in gates):return depth
 if depth>=6:return 99
 return max(check(v,w,depth+1) for v,w in zip(cut(positive),zip(*[cut(g) for g in gates])))
tbl=[(0,152,0,700,1000),(152,180,0,700,920),(180,200,0,685,860),(200,220,0,655,840),(220,240,24,605,900),(240,270,46,545,890),(270,300,78,505,900),(300,350,109,455,870),(350,400,158,409,800),(400,450,204,366,740),(450,500,249,323,680),(500,550,292,100,300),(550,600,335,100,300),(600,708,379,100,300),(707,1000,475,0,0)]
P,F,V=22,22,16
for x,X,j,w,th in tbl:
 c=d(.19 if x>=500 else .135)
 ee=1
 D=d(1.46)+d(1.98)*(q-1)+d(7.5)*(s-1)**2*(s+1)+P*q*QQ(j,1000)**2
 B=(D+V*q)*(1+s)-d(.152)**2/d(.00288)*q
 w=QQ(w,1000);th=QQ(th,1000)
 cs=[0,1,2,4,6]
 depth=0
 for l,h in zip(cs,cs[1:]+[None]):
  if l<1:p=(1+q)**2*(3+q);n=w*16
  else:p=s**9;n=w*(q*q+th*q*(q-1)+th**2*(q-1)**2/2)
  E=(d(.012)*p+n)*D
  assert (min(coeff(D,l,h,12))>=0 and min(coeff(B,l,h,12))>=0)
  for bnd in [max(0,x-151),max(100 if x==0 else 0,X-99)]:
   y=QQ(bnd,1000)
   for tail in ([d(.02)*(s-1)**4,d(.11)*s] if l>=1 else [R.zero]):
    H=F*((c*y*y+tail)*B-y*y*q*q*(1+s))
    L=(E-p)*B+H*p
    G=4*E*H*p*B-L*L
    a,v,z=coeff(H,l,h,12),coeff(L,l,h,20),coeff(G,l,h,40)
    m=check(a,[v,z]) if h else (0 if min(a)>=0 and min(v)>=0 else 99)
    depth=max(depth,m)
    assert m<99,(x,bnd,l)
 print(x,depth)

# Complete square in sqrt(t-1)
R,s,r=ring("s,r",QQ)
u=s
a=u*u
t=1+r*r
ht=1+r*r/2
P,F,W=22,22,16
n=d(.00020)+d(.0511)*a
m=d(.034);g=d(.071);c=d(.023)
ns=d(.227)*u+d(.0042)
N0=m*m*t+g*g*(r*r+c)+m*g*(d(.38)*t+(r*r+c)/d(.38))
Y=d(1.03)*(n+N0+2*ns*(m*ht+g*(r+d(.152)))+d(.00067)*t)
ly=d(1.6)*Y+d(.036)
C=d(7.5)+P*d(.083)/d(1.8125); A=P/d(1.8125)+F*d(.62)
pr=d(.0225)*(C*d(.033)+(C*d(1.091)+A+d(1.12)*C*C/(4*A))*a)
J0=d(1.46)-d(1.98)*d(.005)+pr+W*Y+d(.58)*ly
cov=d(.117)*d(1.44)*((d(2.6)*Y+d(.036))/d(.76)+d(.19))+d(.0054)*ht
J1=d(1.46)*(d(.036)*ht+d(.111)*u*(Y/d(.47)+d(.1175)))+d(.52)*cov+d(1.175)*pr
J2=d(1.46)*((d(1.013)-a/d(1.82))/d(.46)-d(.9555))+d(.52)*d(1.38)*d(.083)+d(1.38)*pr
T=d(.775)*a-d(.0075);ff=d(.49)**2
V=J0+2*J1*d(1.045)*u+J2*d(1.091)*a+d(1.462)*r*r-(d(.449)*t+2*d(.67)*T*(d(.956)+d(.29)*r)+T*T)/ff
assert V.degree(r)==2
RR,x=ring("x",QQ)
def co(p,j):return sum((v*x**i for (i,k),v in p.items() if k==j),RR.zero)
A0,A1,A2=[co(V,j) for j in range(3)]
for j in [A0,A1,A2]:print([round(float(v),8) for k,v in sorted(j.items())])
for l,h in [(.12,.4),(.4,.55),(.55,.643)]:
 vals=[min(coeff(g,l,h,16)) for g in (-A0,-A2,-A1 if l==.55 else 4*A0*A2-A1**2)]
 print(l,[float(v) for v in vals]);assert min(vals)>0
small=J0-d(.449)*t/ff
Y0=[co(small,j).evaluate(x,d(.12)) for j in range(3)]
print('small',[float(v) for v in Y0])
assert Y0[2]<0 and 4*Y0[0]*Y0[2]>Y0[1]**2
