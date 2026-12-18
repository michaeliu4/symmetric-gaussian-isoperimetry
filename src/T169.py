import sympy as S
from math import comb
s=S.symbols('s')
q=s*s;H=(s-1)**2*(1+s)
r=lambda x:S.Rational(str(x))
def check(xx,a,b,k=0):
 out=[]
 for c in xx:
  pol=S.Poly(c,s)
  if pol.is_zero:return k
  n=pol.degree()
  y=S.Poly(c.subs(s, a+s if b is None else a+(b-a)*s).expand(),s)
  if b is None:
   if min(y.all_coeffs())>=0:return k
   continue
  cc=[y.nth(i)/comb(n,i) for i in range(n+1)]
  if all(sum(comb(j,i)*cc[i] for i in range(j+1))>=0 for j in range(n+1)):return k
 assert b!=None and k<12,(a,b,k)
 t=(a+b)/2
 return max(check(xx,a,t,k+1),check(xx,t,b,k+1))
def test(xx,v):
 return max([check(xx,r(a),r(b) if b!=None else None) for a,b in v])

rows=[(28,.040,.105,1.69,2.64,3.88,.23,1.53),(28,.040,.12,1.61,2.38,3.80,.17,1.50),(28,.045,.125,1.70,2.54,3.32,.19,1.55),(28,.045,.135,1.66,2.40,3.02,.17,1.53),(28,.050,.147,1.685,2.403,2.88,.145,1.56),(28,.055,.172,1.66,2.186,1.91,.10,1.55)]
for row in rows:
 V,amp,phi,K0,C0,H0,D0,Wf=map(r,row)
 D=K0+C0*(q-1)+H0*H
 A=S.cancel((D*(1/K0+(1/K0-C0/K0**2)*(q-1)+D0*H)-q)/(s-1)**2)
 e=[test([D-Wf*q],[(0,1),(1,2),(2,None)]),test([A],[(0,1),(1,2),(2,None)])]
 for a,a1,w,t,c in [(0,.26,.60,.65,.135),(.26,.3,.50,.65,.135),(.30,.35,.40,.65,.135),(.35,.38,.30,.7,.135),(.38,.4,.36,.7,.135),(.4,.45,.33,.7,.135),(.45,.5,.31,.65,.135),(.5,.708,.10,.30,.19),(.707,1,0,0,.19)]:
  a,a1,w,t,c=map(r,[a,a1,w,t,c]);res=[]
  for i,tail in enumerate([0,r(.02)*(s-1)**4,r(.11)*s]):
   u,v=(16*w,(1+q)**2*(3+q)) if not i else (w*(q*q+t*q*(q-1)+t*t*(q-1)**2/2),s**9)
   A=u+(r(.012)+phi)*v
   for d in [max(0,a-r(.223607)),max(a1-r(.20),r(.223607) if a==0 else 0)]:
    for left in ([True,False] if i else [True]):
     Q=(V+(0 if left else r(8.8)*(s-4)))*(1+s)-r(.05)/r(.00288)
     B=((tail+c*d*d)*Q-q*(1+s)*d*d);P=A*B+amp*amp*Q*(A*D-v)
     z=[(0,1)] if not i else ([(1,2),(2,4)] if left else [(4,6),(6,None)])
     if i and left and r(.26)<=a<r(.38): z=[(1,1.10),(1.90,2),(2,4)]
     res.append(max(test([B],z),test([P],z)))
  e.append(max(res))
 
 D14=r(1.574)*q+r(.566)*(q-1)+r(4.05)*H
 ratio=r(.040)/amp
 e.append(test([D-D14*ratio**2-(1-ratio)**2/(phi-r(.10))],[(1.10,1.90)]))
 e.append(test([r(.0165)-r(.016)*(s-1)-amp**2*(1/(phi+r(.012))-D)],[(1,2.5)]))
 print(amp,phi,e,flush=True)

