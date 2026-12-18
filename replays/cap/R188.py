from fractions import Fraction as F
def rows(s):return list(map(F,s.split()))
def poly(A):
 y,a,B,V,l,h0,mu,m,b,P,delta,f,beta,c,tau,tp=rows(A)
 C=lambda t: F(str(t))
 def cp(r,end):
  Z=C(2.198)*(1-(1-B/2)*r*r+B*h0*r-l*b*b/4)+P*C(.735)*(l+h0*r)
  A=C(6.4)*tau*(1-B*l-tau*Z/2-P*P*l/(tau*(2-C(1.25)*P))-P*mu*h0*r)
  E=(V/(C(6.4)*tp)*A+end*V*(tp*Z/2+P*P*l/(16*tp*(2-C(1.25)*P))+P*mu*h0*r/4))*4/(3*(1-B))-end*V*(1-B*l)/(3*(1-b*b/2))
  H=end*(l+h0*r)*V+y*((B*A+end*P*P*(l+(r+h0)**2/2)*V)/(1+m)+end*P*P*l*V/C(1.979))
  out=[A]
  for nu in (0,C(.275)):
   D=delta*(1-P*P)*A-(end*nu*V+(1-nu)*E)
   gap=f*D+(delta*b*(beta-c*delta)+C(.046)*b**3/4)*A-P*(C(.1618)*l*end*V+C(.1325)*H)
   out.extend([D,gap])
  return out
 for end in (0,1):
  out=[]
  for u,v,w in zip(cp(0,end),cp(1,end),cp(-1,end)):
   d=(v-w)/2;e=(v+w)/2-u
   assert e>0 and 4*u*e>d*d
   out.append(float(u-d*d/(4*e)))
  print(end,*out)
poly('.631 .159 .040 .242 .900 .949 .373 .936 .25083 .254 .333 .102 .139 .094 .41 .38')
poly('.590 .153 .040 .165 1.29 1.136 .385 .950 .2591 .262 .347 .101 .137 .095 .40 .36')
poly('.557 .150 .040 .099 1.33 1.154 .410 .940 .267 .281 .370 .098 .133 .096 .40 .36')