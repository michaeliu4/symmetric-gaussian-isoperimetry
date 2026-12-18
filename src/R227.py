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

for row in [[.51809,.28766,-.24975,.46834,.42919,4.0865]]:
 P0,A,B,C,F,D=map(q,row)
 M=q(1.030)
 w=s*z-q(.975);P=P0+A*(s*s-1)+B*w+C*w**2+D*(s-M*(1+w))**2+F*(s-M*(1+w))
 for i,l in enumerate(rows):
  W=Poly(P-l,z);a,b,cD=W.all_coeffs()
  j,k,h=Poly(4*a*cD-b*b,s).all_coeffs()[:3]
  print('all z',float(h-k*k/(4*j)))
  assert j>0 and h-k*k/(4*j)>0
  assert max(Poly(P.diff(z).subs(z,q(.20)),s).all_coeffs())<=0
  u0=P-blend(.96,l)
  print(i,chk(-u0.diff(s).subs(s,0)**2+2*u0.diff(s,2)*u0.subs(s,0),0,1,.2,.96))

 h=q(.0934)*q(.37)+q(.0734)*q(.447)
 assert q(2.04)*h-q(.389)<-q(.25)
 assert q(.04)*(q(3.06)*q(.447)-q(.25))**2<q(.0074)*4*q(3.85)*q(.447)
 assert q(.10063)+q(.067)**2+q(.017)*q(.0734)+q(.00801)+q(.0074)<q(.123)
 assert q(.16327)+q(.017)*q(.0934)<q(.165)
 assert C/2+D*q(.123)/2>A
 for y0 in map(q,[.5,.80,.84,.88,.92]):
  V=min(q(1.323),q(1.290)-q(.88)*(y0-q(.84)),q(1.213)-q(1.78)*(y0-q(.90)),q(1.105)-q(2.30)*(y0-q(.95)))-q(.96)
  L=min(q(.447),q(1.733)*(1-y0))
  def bound(y,r):
   H=r*y
   return max(P0-A*(H+r*L)+B*(q(.025)-H)+C*((q(.025)-H)**2+r*L/2)+D*(d*d+r*(q(.165)*V+q(.123)*L)/2)+F*d
    for d in (1-q(1.025)*M+(M-q(.5))*H,1-q(1.025)*M+(M-1/q(1.963))*H-r*(L+q(.525))/q(1.963)))
  print('corners Y=',y0,*[float(bound(y,r)) for y in (y0,1) for r in map(q,[.0225,.04])])
  assert max(bound(y,r) for y in (y0,1) for r in map(q,[.0225,.04]))<q(.50892)
