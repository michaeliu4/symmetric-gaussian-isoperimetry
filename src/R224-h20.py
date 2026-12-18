from sympy import symbols,Rational as Q,Poly,expand
from math import comb
s,u,z=symbols('s u z')
q=lambda x:Q(str(x))
H=q(.345)+q(.735)*s
L=q(.27)+q(.22)*s
rows=[L+q(.075)*(1-s/q(.7)),L,L+q(.35)*(s-q(1.015)),L+q(.35)*(s-q(1.015))+q(.08)*(s-q(1.18))]
r=u**2*(1+(q(.18)+q(.4)*u+q(.3)*u**4)*(1-u))
def blend(z0,l):
 return H+(l-H)*r.subs(u,(z-q(.2))/(q(z0)-q(.2)))
def bk(n,k,i):
 return Q(comb(k,i),comb(n,i))
def cv(p,a,b,n):
 if b is None:
  return [[0 if k>i else comb(i,k)*a**(i-k) for i in range(n+1)] for k in range(n+1)]
 return [[sum(comb(i,j)*a**(i-j)*(b-a)**j*bk(n,k,j) for j in range(min(k,i)+1)) for i in range(n+1)] for k in range(n+1)]
def chk(P,x0,x1,y0,y1,mx=12):
 W=Poly(P,s,z);n,m=W.degree_list();cells=0
 terms=W.terms()
 def test(a,b,c,d,L):
  S=cv(P,a,b,n);U=cv(P,c,d,m)
  V=[[sum(S[k][i]*v for (i,j0),v in terms if j0==j) for j in range(m+1)] for k in range(n+1)]
  v=min(sum(A*B for A,B in zip(row,col)) for row in V for col in U)
  if v>0:return 1,L,float(v)
  if L>=mx:
   return 1,L,float(v)
  if L%2==0 and b is not None and n:
   A=test(a,(a+b)/2,c,d,L+1);B=test((a+b)/2,b,c,d,L+1)
  else:A=test(a,b,c,(c+d)/2,L+1);B=test(a,b,(c+d)/2,d,L+1)
  return A[0]+B[0],max(A[1],B[1]),min(A[2],B[2])
 res=test(*[q(x) if x!=None else None for x in [x0,x1,y0,y1]],0)
 assert res[2]>0
 return res
v=Poly((q(.45)*q(.73)-q(.253125)*u*r.diff(u)),u)
assert min(sum(v.nth(i)*row[i] for i in range(v.degree()+1)) for a in range(64) for row in cv(v,Q(a,64),Q(a+1,64),v.degree()))>0
for P0,A,B,C,D,M,c0,ah in [[.49869,.23113,-.14675,.8831,3.3451,.985,.8,.15],[.49828,.22871,-.13489,.8486,3.9871,.985,1.,.20]]:
 P0,A,B,C,D,M,c,ah=map(q,[P0,A,B,C,D,M,c0,ah])
 w=s*z-q(.975);P=P0+A*(s*s-1)+B*w+C*w**2+D*(s-M*(1+w))**2
 for i,l in enumerate(rows):
  W=Poly(P-l,z);a,b,cD=W.all_coeffs()
  j,k,h=Poly(4*a*cD-b*b,s).all_coeffs()[:3]
  print('all z',float(h-k*k/(4*j)))
  assert j>0 and h-k*k/(4*j)>0
  assert max(Poly(P.diff(z).subs(z,q(.20)),s).all_coeffs())<=0
  u0=P-blend(.96,l)
  print(i,chk(-u0.diff(s).subs(s,0)**2+2*u0.diff(s,2)*u0.subs(s,0),0,1,.2,.7),chk(u0,0,.75,.7,.96),chk(u0,1.4,None,.7,.96))
  h=q(.45)*(H-l)
  for z0,z1,t in [(.7,.93,blend(.93,l)),(.93,.96,l)]:
   test=4*c*s**4*z*(z*(P-t)-(ah-q(.22)*z)*h)-(q(1.323)-z**2)*h*h
   print(i,z0,chk(P-t,.75,1.4,z0,z1),chk(test,.75,1.4,z0,z1))
 