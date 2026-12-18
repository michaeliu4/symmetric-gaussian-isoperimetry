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
 assert min(c0)>0
 return p.degree_list(),float(min(c0))


# y denotes a, b denotes z here.
cuts=[q(.11),q(.196),q(.19803),q(.20664),q(.21402),q(.2214),q(.23001),q(.246)]
ms=[q(1.330),q(1.325)-q(.28)*(y/q(.246)-q(.78)),q(1.315)-q(.49)*(y/q(.246)-q(.805)),q(1.291)-q(.95)*(y/q(.246)-q(.84)),q(1.256)-q(1.35)*(y/q(.246)-q(.87)),q(1.207)-q(1.8)*(y/q(.246)-q(.90)),q(1.105)-q(2.95)*(y/q(.246)-q(.95))]
for l,h,m in zip(cuts,cuts[1:],ms):
 X=q(.6015)+q(1.31)*(q(.8)-b)+(y-q(.196) if l==q(.11) else 0) - (q(.70)*(y-q(.21402)) if l>=q(.21402) else 0)-(q(1.30)*(y-q(.23001)) if l>=q(.23001) else 0)
 D=m*m*X-y*b*(3*m-2*b*b)
 for P in [D,(m-y*y)*D**2-(m-2*y*y)**2*(m-b*b)**3]:
  lo=min(check(P,(l,h),(q(u),q(v)))[1] for u,v in [(.77,.80),(.80,.85),(.85,.9),(.9,.95),(.95,.975)])
  print(lo); assert lo>0
# 14 Legendre envelope for 1<=s<=2.5
for row in [[0.025,0.018,1.594,0.742,6.52],[0.025,0.022,1.62,1.062,8.15],[0.04,0.022,1.577,0.912,7.3],[0.04,0.026,1.639,1.063,5.7],[0.06,0.022,1.522,0.733,6.36],[0.06,0.026,1.573,0.942,5.1],[0.06,0.03,1.624,0.865,5.11],[0.06,0.035,1.662,0.803,5.67],[0.08,0.026,1.505,0.837,5.8],[0.08,0.03,1.563,0.76,4.53],[0.08,0.035,1.604,0.698,4.56],[0.1,0.03,1.506,0.667,4.04],[0.1,0.035,1.548,0.606,4.05],[0.1,0.04,1.574,0.566,4.05]]:
 phi,A,K,B,H=map(q,row)
 P=q(.0165)-q(.016)*(y-1)-A**2*(1/(phi+q(.012))-K*y*y-B*(y*y-1)-H*(y-1)**2*(1+y))
 lo=min(check(P,(1+q(i)/20,1+q(i+1)/20))[1] for i in range(30))
 print(lo); assert lo>0
