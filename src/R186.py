from fractions import Fraction as F
def rows(s):return list(map(F,s.split()))
def poly(A):
 y,a,B,V,l,h0,mu,m,b,P,delta,f,beta,c,tau,tp=rows(A)
 C=lambda t: F(str(t))
 def cp(r):
  Z=C(2.198)*(1-(1-B/2)*r*r+B*h0*r)+P*C(.81)*(l+h0*r)
  A=C(6.4)*tau*(1-B*l-tau*Z/2-P*P*l/(tau*(2-C(1.25)*P))-P*mu*h0*r)
  E=(V/(C(6.4)*tp)*A+V*(tp*Z/2+P*P*l/(4*tp*(2-C(1.25)*P))+P*mu*h0*r/2))/(1-B)
  H=(l+h0*r)*V+y*((B*A+P*P*(l+(r+h0)**2/2)*V)/(1+m)+P*P*l*V/C(1.98))
  out=[A]
  for nu in (0,C(.26)):
   D=delta*(1-P*P)*A-(nu*V+(1-nu)*E)
   gap=f*D+delta*b*(beta-c*delta)*A-P*(C(.162)*l*V+C(.163)*H)
   out.extend([D,gap])
  return out
 for a,v,w in zip(cp(0),cp(1),cp(-1)):
  d=(v-w)/2;e=(v+w)/2-a;assert e>0 and 4*a*e>d*d
  print(*(float(z) for z in [a,d,e,a-d*d/(4*e)]))
poly('.618 .155 .039 .219 .923 .961 .373 .936 .25083 .254 .346 .102 .139 .094 .41 .38')
poly('.578 .150 .039 .143 1.28 1.132 .40 .94 .2591 .262 .359 .101 .137 .095 .41 .38')
