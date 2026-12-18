from fractions import Fraction as F
from math import comb
import sympy as S
y,b=S.symbols("y b")
q=lambda x:S.Rational(str(x))
g=q(.489)
def check(P,Y=(q(.79),1),B=(q(.20),q(.22))):
 p=S.Poly(P.expand(),y,b)
 def bs(i,j,N,l,r):
  return sum(l**(i-k)*(r-l)**k*comb(i,k)*q(comb(j,k))/comb(N,k) for k in range(min(i,j)+1))
 n,m=p.degree_list()
 u=[[bs(i,j,n,*Y) for i in range(n+1)] for j in range(n+1)]
 v=[[bs(i,j,m,*B) for i in range(m+1)] for j in range(m+1)]
 c0=[sum(z*u[i][r]*v[j][t] for (r,t),z in p.terms()) for i in range(n+1) for j in range(m+1)]
 return p.degree_list(),float(min(c0))

for w,edges in [(q(1.33)-q(1.08)*y,[.665,.72,.76,.80]),(q(2.375)*(1-y),[.80,.84,.89,.93,.965,1])]:
 e=(1/g+b)*(1-w)**2;C=(1+g*b)**2
 B=b*b*y; E=1-y-q(.118)*b*b
 eps=(1+b*y)*(y/g-1)*w**2
 D=1+2*w*(y/g-1)+w**2*(1-(2+b*y)*y/g)
 J=D*C+e*(y-g)*(2+b*(g+y))
 U=q(1.161);V=q(2.36)
 for P in (J,C-U*b*b*J):
    print(check(P,(q(edges[0]),q(edges[-1]))))
 for target in [q(.330),q(.289)-q(.85)*(y-q(.85)),q(.217)-q(1.83)*(y-q(.9)),q(.104)-q(2.66)*(y-q(.95)),q(.015)-q(3.18)*(y-q(.98))]:
   vals=[]
   for o in (q(.597),q(.76)):
    for L in (0,q(1.787)*E):
     P=C*(target+B-eps*(1-B)-e*(1+b/o)*E-(D*b*b-b*e/o)*L)-b*b*J*(U*(target+b*b*(y-L))+V*L)
     vals.append(min(check(P,(q(l),q(r)))[1] for l,r in zip(edges,edges[1:])))
   print(target,vals,flush=True)
