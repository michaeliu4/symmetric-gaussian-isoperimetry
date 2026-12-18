from mpmath import iv as m
from functools import lru_cache
m.dps=245
def d(x):return m.mpf(str(x))
def ang(a,Z):
 x=d(a)
 if not Z:
  j=1 if a>1 else round(a**-2)
  return [(d(1),1/m.sqrt(j),d(j),d(0),d(0))]
 z=d(Z);r=d('.15');M=d('1.38');D=M-z*z;K=z*x-r;A=x+z*K/D;B=r*K/D
 p=(A+m.sqrt(A*A-4*B))/2;q=B/p;w=(x-q)/(p-q)
 assert p<1 and p>d('.63') and q<d('.10') and 0<w<1
 return [(d(1),p,w/(p*p),q,(1-w)/(q*q))]
def pts(a,Z):
 if Z:return ang(a,Z)
 x=d(a);j=3 if a<.57735026919 else 2;l=1/m.sqrt(j+1);h=1/m.sqrt(j);w=(x-l)/(h-l)
 return [(w,h,d(j),d(0),d(0)),(1-w,l,d(j+1),d(0),d(0))]
def mom(p,N,q,H,C1,C2,l,r,cut):
 # exact outer moment recurrence
 L=1+p*l;R=1+p*r if not cut else d(0)
 assert L>0 and (cut or R>0)
 hL=L**(N+1);hR=R**(N+1) if not cut else d(0)
 i=0;v=[]
 for n in range(243):
  i=(hR-hL-n*i)/(p*(n+N+1))
  v.append(i);hL*=l;hR*=r
 j0=j1=j2=h1=h2=d(0);f=d(1);C=C1-N*p-H*q
 for n in range(241):
  j0+=f*v[n];j1+=f*v[n+1];j2+=f*v[n+2]
  f,h1,h2=((C+H*q-n*q)*f+(2*C2+C*q)*h1+2*C2*q*h2)/(n+1),f,h1
 return j0,j1,j2
@lru_cache(None)
def J(a,z,sign,wb):
 w=d(wb);lower=wb!=.61
 cp=sign>0
 c=d('.614') if cp else d('.489')
 U=d('3.70') if cp else d(2)
 j=s=d(0)
 for wt,p,N,q,H in pts(a,z):
  p*=sign;q*=sign;cut=not cp;end=U if cp else -1/p
  if abs(wt)<d('1e-150'):continue
  if lower:
   C1=d('-.15')*w if cp else d('.10')*w
   M=mom(p,N,q,H,C1,-w*w/2,d(0),end,cut)
   j+=wt*M[0]*(1 if cp else m.exp(d('-.005')))
  else:
   C1=d('-.10')*w if cp else d('.15')*(w-d('.016'))
   R=d('1.4')*d('.78' if cp else '.95')
   if not cp and end<R:R=end
   for i,(L,T) in enumerate([(d(0),R),(R,end)]):
    if float(L.a)>=float(T.a):continue
    m0,m1,m2=mom(p,N,q,H,C1-i*d('.05')/d('1.4'),-w*w/2,L,T,cut and float(T.a)==float(end.a))
    amp=wt*m.exp(i*d('.05')*d('.78' if cp else '.95'))
    j+=amp*m0;s+=amp*(m2/2+m1*d('.05' if cp else '-.075')/w)
 return 4*c*(j+w*w*s),4*c*s
def pair(l,r,z,wb):
 A=B=d(0)
 for a,zz,sg,c in [(l,0,1,1),(r,z,1,-1),(r,0,-1,1),(l,z,-1,-1)]:
  h,t=J(a,zz,sg,wb);A+=c*h;B+=c*t
 return A,B
L=[(.745,.128,.161),(.775,.163,.171),(.795,.186,.176),(.81,.204,.181),(.822,.219,.184),(.831,.231,.187),(.839,.244,.194),(.844,.252,.198)]
for Z,A,D in L:
 l=.50;R=round(.5+1.261*(.851-Z),6);V=[]
 for r in [.506,.513,.521,.531,.542,.555,.570,.587,.605,.625,.650]:
  r=min(r,R)
  if r<=l:break
  u,v=pair(l,r,Z,.61)
  B=[u-(v-d(D))/d(s)**2-d(A)-d('.56')*(d(r)-d('.5')) for s in [1.4,2.1]]
  low=pair(l,r,Z,1)[0];med=pair(l,r,Z,.8)[0]
  V.append([float(t.a) for t in [*B,low,med]])
  l=r
 print(Z,*[round(min(a),8) for a in zip(*V)],flush=True)
