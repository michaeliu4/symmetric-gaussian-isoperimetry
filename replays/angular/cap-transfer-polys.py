"""Independent exact scalar certificates for the cap's transported kernel interfaces."""
import sympy as S,json
from math import comb
from pathlib import Path
R=S.Rational
r,w,a,t=S.symbols('r w a t')
out={}
def bern(poly,vars,rect,degs=None):
 p=S.Poly(poly,*vars);degs=degs or p.degree_list();terms=p.terms()
 def tr(n,lo,hi):return [[sum(R(comb(k,j)*comb(i,j),comb(n,j))*lo**(k-j)*(hi-lo)**j for j in range(min(i,k)+1))for k in range(n+1)]for i in range(n+1)]
 mats=[tr(n,*cell) for n,cell in zip(degs,rect)]
 from itertools import product
 vals=[]
 for ix in product(*(range(n+1)for n in degs)):
  vals.append(sum(co*S.prod(mats[d][ix[d]][powers[d]] for d in range(len(vars)))for powers,co in terms))
 return min(vals)
# Reciprocal-radius concavity for q=s^2<=9.
cc=lambda i:R(2,(i+2)*(i+3))
vals=[R(2*(j+1)*(j-6),9*(j+3)*(j+4))+sum(cc(i)*cc(j-i) for i in range(j+1)) for j in range(6)]
assert vals[:2]==[0,0] and min(vals[2:])>0
out['R156_coefficients_0_to_5']=list(map(str,vals))
T0=1+r/3+r*r/(36+6*r)
assert S.cancel(1/T0+r-T0-r*S.diff(T0,r)-2*r**3/((r+6)**2*(r*r+6*r+12)))==0
kp=lambda m:m*(r**5+18*r**4+140*r**3+576*r*r+1248*r+1152)-(2*r**5+35*r**4+234*r**3+796*r*r+1408*r+1056)
for m,cut in [(R(1),R('.287')),(R('1.009'),R('.41')),(R('1.05'),R('.58'))]:
 p=S.Poly(kp(m),r);assert all(p.nth(i)<0 for i in range(1,6)) and p.eval(cut)>0
 out['K_'+str(m)]=str(p.eval(cut))
assert min(S.Poly(kp(2),r).all_coeffs())>=0
Ypoly=S.cancel(((1-R('.07')*r*r)*T0**3-1-r*T0)*(36+6*r)**3/(r*r))
val=bern(Ypoly,[r],[(R(0),R('.41'))],[6]);assert val>96;out['Y_min']=str(val)
assert R('.43')*R('.164')**2*R('1.75')/(1+R('.164')*R('1.75'))<R('.01573')
X=a*w*w*(R('.22')+w)/3
mid=(1+R('.016')*w)*(1+X+X*X/2+X**3/6)-1+R('.07')*(a*w)**2-(1+R('1.009')*a*w)*X
val=bern(mid,[w,a],[(R('1.75'),R('2.50')),(R(0),R('.164'))],[10,3]);assert val>R('.00954');out['mid_min']=str(val)
# Direct construction of the tangent majorant after rational parametrization.
Rc=R('1.4142');c=R('.204');A=1+t*t;B=1-t*t;C=A+Rc*B;E=B+2*t
v=S.symbols('v')
def reduced(j):
 ph=S.Poly(S.div(j*v**(j+2)-(j+2)*v**j+2,(v-1)**2)[0],v)
 assert min(ph.all_coeffs())>0
 return sum(ph.nth(i)*A**(5-j+i)*(Rc*B)**(j-i) for i in range(j+1))/(2*Rc**(j+2))
p=R('.1325')*A**5*C*C-E*B*(R('1.253315')*(reduced(1)+c*c*reduced(3)/2+c**4*reduced(5)/8)-c*A**3*C*C/4-c**3*(A*A+B*B)*A*C*C/12)
vals=[bern(p,[t],[(lo,hi)],[14])for lo,hi in [(R(0),R('.25')),(R('.25'),R('.5')),(R('.5'),R(1))]]
assert min(vals)>0;out['R187_scalar_min']=list(map(str,vals))
# R270's two rational pointwise inequalities and monotonicity.
expr1=1+R(7,6)*r-(1+r/6)/(1+2*r/3)*(1/(1+r/3)+2*r)
expr2=1-r/6+R(7,36)*r*r-(1+r/6)**3/(1+2*r/3)
for name,expr in [('ratio1',expr1),('ratio2',expr2)]:
 numer=S.fraction(S.cancel(expr))[0];assert min(S.Poly(numer,r).all_coeffs())>=0;out[name]=str(S.factor(expr))
assert R(1,2)**2-4*R(7,9)*2<0
q=R('.094')*R(5,24)+min(R(0),(R('.089')*(R(2,3)-R('.455'))**2-R('.128')*(R('.91')-R(2,3))**2)/R('1.82'))
assert q>R('.01760');out['R270_integrated_gain']=str(q)
# Positivity of all terminal denominator and signed-debit conditions.
for b0,P in [(R('.25083'),R('.254')),(R('.25910'),R('.262')),(R('.267'),R('.283'))]:
 assert R('.735')*P>R('5.562')*b0*b0/4
 assert R('.098')*b0/2>R('.012')
out['signed_debits']='passed'
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2));print('ALL EXACT TRANSPORT POLYNOMIAL CHECKS PASSED')
