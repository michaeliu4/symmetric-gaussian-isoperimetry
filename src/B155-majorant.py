from sympy import symbols,Rational as Q,Poly,expand
from math import comb
s,u,z=symbols('s u z')
q=lambda x:Q(str(x))
H0=q(.39)+q(.67)*s
Hs=[H0,H0+q(.065)*(s-q(1.18))]
H=H0
L=q(.27)+q(.22)*s
rows=[L+q(.12)*(1-s/q(.7)),L,L+q(.35)*(s-q(1.015)),L+q(.35)*(s-q(1.015))+q(.08)*(s-q(1.18))]
r=u**2*(1+(q(.18)+q(.4)*u+q(.3)*u**4)*(1-u))
def blend(z0,l):
 return H+(l-H)*r.subs(u,(z-q(.25))/(q(z0)-q(.25)))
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

for row in [[.5204,.308752,-.269145,.281272,.353827,3.545588],[.51620,.291784,-.225534,.421234,.385150,4.210018],[.51354,.270509,-.184901,.512230,.464577,5.360911]]:
 P0,A,B,C,F,D=map(q,row)
 M=q(1.030)
 w=s*z-q(.975);P=P0+A*(s*s-1)+B*w+C*w**2+D*(s-M*(1+w))**2+F*(s-M*(1+w))
 for i,l in enumerate(rows):
  W=Poly(P-l,z);a,b,cD=W.all_coeffs()
  W2=Poly(4*a*cD-b*b,s)
  assert W2.degree()==4 and W2.nth(0)==0 and W2.nth(1)==0
  j,k,h=[W2.nth(i) for i in (4,3,2)]
  print('all z',float(h-k*k/(4*j)))
  assert j>0 and h-k*k/(4*j)>0
  assert max(Poly(P.diff(z).subs(z,q(.25)),s).all_coeffs())<=0
  for H in Hs:
   u0=P-blend(.96,l)
   print(i,chk(-u0.diff(s).subs(s,0)**2+2*u0.diff(s,2)*u0.subs(s,0),0,1,.25,.96,mx=16))


