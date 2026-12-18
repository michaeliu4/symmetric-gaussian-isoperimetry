"""Independent rational enclosures for R297/R299/R302/R303 feedback."""
from fractions import Fraction as Q
from math import isqrt
def q(x):return Q(str(x))
def rt(x,up=0):
 d=10**30;return Q(isqrt(x.numerator*d*d//x.denominator)+up,d)
l,P=q('.2591'),q('.262')
def froot(v):return ((rt(4*v*(1-v)+P*P*v*v)+P*v)/2,(rt(4*v*(1-v)+P*P*v*v,1)+P*v)/2)
def rootcheck(v,A,amin,G,R,c,g,sigma):
 fl,fu=froot(v)
 E=l*(v-A*fu)**2/(fu*(1-amin*fl))
 assert E>G
 r=g*l
 C=[max(r/(1-v+l*r)+R/r*(1/sigma+i/(1-P*c)),fu/(1-v+l*fu)+R/fl*(1/sigma+i/(1-P*c))) for i in [0,1]]
 return E-G,fu,*C
def rowfeedback(d,amin,A,c,v,eta,sigma,j,om):
 r=q('.47')*l
 U=(A/r)**2*(1+1/sigma)
 al=(1-P*c)*(1-P*r)/((1+c)*(1+r))
 H1=l*(1+l)*r*c/((1+c)*(1+r))
 Z=al-H1+l/om;H=eta*al-H1*U;X=P*(1+P/q('.690'))
 be=q('.604')*P*P/(eta*(1-P*c));ga=j/(eta*(1-P*c))-(1-eta)/eta
 assert Z>H>0 and (Z-H)*be-ga*H1>0 and 0<ga<1
 G=max((((Z-H)*be-ga*H1)*(d*a*a+P*a-1)+ga*X*(q('.2581')-a))/(Z-H+ga*H) for a in [amin,A])
 margin,fu,C0,C1=rootcheck(v,A,amin,G,G,c,q('.47'),sigma)
 return G,margin,C0,C1,fu

for title,amin,A,cs,vs,eta,sg,j,om,caps in [
 ('R297',['.2171','.2120','.2073','.2028','.1987'],['.2386','.2354','.2324','.2288','.2259'],['1','.75','.70'],[['.312']*5,['.293']*5,['.252','.262','.271','.278','.285']],'.93','.634','.320','.715',[['.02001','.0022','.681','.734'],['.01793','.0011','.650','.695'],['.01756','.00012','.639','.684']]),
 ('R299',['.1948','.1911','.1876','.1843'],['.22306','.21952','.21619','.21296'],['1.05','.81','.75'],[['.328']*4,['.310']*4,['.294','.298','.301','.305']],'.94','.611','.315','.720',[['.02522','.00133','.720','.798'],['.02266','.00053','.689','.746'],['.02209','.00015','.681','.736']])]:
 ds=list(range(20,25)) if title=='R297' else list(range(25,29))
 for i,(cc,vv,cap) in enumerate(zip(cs,vs,caps)):
  vals=[]
  for d,aa,AA,v in zip(ds,amin,A,vv):
   aa,AA,cc1,v=map(q,[aa,AA,cc,v]);assert d*aa*aa+P*aa<1
   vals.append(rowfeedback(d,aa,AA,cc1,v,*map(q,[eta,sg,j,om])))
  res=[max(z[0] for z in vals),min(z[1] for z in vals),max(z[2] for z in vals),max(z[3] for z in vals)]
  targets=list(map(q,cap));assert res[0]<targets[0] and res[1]>targets[1] and res[2]<targets[2] and res[3]<targets[3]
  print(title,cc,*map(float,res))
  if i==2:print(title,'per-d G/F',[(d,float(z[0]),float(z[4])) for d,z in zip(ds,vals)])

# R302 ratio-conditioned feedback; the Schur cost uses R, not Gamma.
g,eta,e,sg=map(q,['.466','.948','.857','.50'])
for cc,v in [('1.17','.400'),('.82','.365'),('.75','.358'),('.73','.356')]:
 c,v=map(q,[cc,v]);nc=(1-P*P*g)*(1-P*c);hc=l*c*g
 U=3*P*P*(q('.82')/g)**2;jstar=q('.337')/q('.604')+P*P
 den=nc*eta-hc*U;assert den>0
 rr=((1-hc/q('.604'))/e-(nc-hc*jstar))/den
 Ac=1-P*c-q('.337');H0=q('.604')*P*P*(q('.300')+q('.212')*P)
 G=H0/Ac;R=H0*rr/(Ac+eta*(1-P*c)*rr)
 assert Ac<eta*(1-P*c)
 out=rootcheck(v,q('.212'),q('.14'),G,R,c,g,sg)
 print('R302',cc,'r/G/R/margin/C0/C1',*[float(x) for x in [rr,G,R,out[0],out[2],out[3]]])
 assert out[3]<{'1.17':q('.82'),'.82':q('.75'),'.75':q('.73'),'.73':q('.73')}[cc]
 if cc=='.73':assert rr<q('.393') and out[2]<q('.705')

# R303 unconditional trace budget, preserving separate R and Gamma prices.
def r303(A,amin,mplus,c,v,sigma):
 D=mplus+P*A
 R=q('.604')*P*P*D/(eta*(1-P*c))
 coeff=(1-P*c-q('.318'))/(eta*(1-P*c));assert 0<coeff<1
 G=R+(1-coeff)*q('.049')*D
 out=rootcheck(v,A,amin,G,R,c,g,sigma)
 return G,R,*out
for c,v,caps in [('1.17','.340',['.02850','.02138','.00022','.737','.797']),('.80','.321',['.02489','.01876','.00018','.704','.7495']),('.75','.319',['.02447','.01845','.00023','.700','.745'])]:
 z=r303(q('.2094'),q('.143'),q('.284'),q(c),q(v),q('.5'));caps=list(map(q,caps))
 assert z[0]<caps[0] and z[1]<caps[1] and z[2]>caps[2] and z[4]<caps[3] and z[5]<caps[4]
 print('R303 broad',c,*map(float,z))
As=list(map(q,['.20931','.20618','.20319','.20032','.19726']));ams=list(map(q,['.1812','.1782','.1754','.1727','.1701']));ms=list(map(q,['.270451','.275231','.279796','.284','.284']))
for c,v,caps in [('.745','.311',['.02426','.01829','.00031','.679','.724']),('.730','.309',['.02414','.01820','.000073','.676','.721'])]:
 zs=[r303(A,am,m,q(c),q(v),q('.582')) for A,am,m in zip(As,ams,ms)]
 res=[max(z[0] for z in zs),max(z[1] for z in zs),min(z[2] for z in zs),max(z[4] for z in zs),max(z[5] for z in zs)];caps=list(map(q,caps))
 assert res[0]<caps[0] and res[1]<caps[1] and res[2]>caps[2] and res[3]<caps[3] and res[4]<caps[4]
 print('R303 narrow',c,*map(float,res))
