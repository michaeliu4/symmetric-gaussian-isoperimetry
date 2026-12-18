from fractions import Fraction as Q
from math import isqrt
def q(x):return Q(str(x))
def rt(x,up=True):
 d=10**30;return Q(isqrt(x.numerator*d*d//x.denominator)+int(up),d)
l,P=q('.2591'),q('.262')
def joint(jmu,shape,B):
 A=q('.33');C=q('1.915')/(q('12.8')*A);h=P*(shape+q('1.1')*q('.075'))/(q('12.8')*A)
 jj=(h+P*P*A*(q('6.4')/q('1.6725')-1)+B*(1-C/2)+(h+jmu*P+C*B)**2/(4*C*(1-B/2)))/(1-C)
 assert A/(1-C)<q('.604');return jj
def mu(a,T,rho,shape,rad=q('.93'),Q0=None):
 if Q0 is None:Q0=1-P*a
 H=rho+rt(rho/rad)
 jtheta=(rt(2/q('1.6725')*(q('1.915')+P*(shape+q('1.1')*q('.075'))*H))+rt(1/rad))**2
 mm=(a+P*(1+P*rt(rho*jtheta)/2)*T/Q0)/(rt(Q0,False)*(1-P*P*rho*T/Q0))
 return jtheta,mm
def Tbound(ds,amin,As,c,j):
 return max(q('.604')*(d*a*a+P*a-1)+j*(1+c)*(q('.2581')-a)/l for d,am,A in zip(ds,amin,As) for a in [am,A])
def width(h,v,cn):
 t=h*h;term=q(1);fs=term
 for j in range(1,11):term*=t/(2*j+1);fs+=term
 fs+=2*term*t/23
 return v*(1+(t-l/cn)*fs)+3*P*P*(fs-1)**2/(16*t)
def recip(cn,La):return 1/(2*(1-La/2)*(1-rt(cn*P/(2-La)))**2)

ds=list(range(20,25));As=list(map(q,['.240','.237','.234','.231','.229']));amin=[q('.1987')]*5
assert 1/(2+q('.111')/(1-P*q('1.78')))>q('.45')
assert joint(q(1),q('.634'),P*q('.240'))<q('.406')
T0=Tbound(ds,amin,As,q('1.78'),q('.406'));assert T0<q('.323')
assert q('.240')+rt(q('.323')/q('.45'))<q('1.10')
jt,mm=mu(q('.240'),q('.323'),q('1.405'),q('.634'));assert jt<q('7.48') and mm<q('.395')
assert joint(q('.395'),q('.634'),P*q('.240'))<q('.320')
T1=Tbound(ds,amin,As,q('1.10'),q('.320'));assert T1<q('.269')
assert 1/(2+(P*q('.240')+P*P*q('1.405')*q('.269'))/(1-P*q('1.10')))>q('.47')
assert q('.240')+rt(q('.269')/q('.47'))<1
print('R296 bootstrap T0/jtheta/mu/T1',*[float(z) for z in [T0,jt,mm,T1]])

ds=list(range(25,29));As=list(map(q,['.22306','.21952','.21619','.21296']));amin=list(map(q,['.1948','.1911','.1876','.1843']))
assert 1/(2+q('.124')/(1-P*q('1.95')))>q('.443')
for c,j,cap,cnext,m in [('1.95','.410','.408','1.20','.443'),('1.20','.410','.354','1.12','.443'),('1.12','.320','.315','1.05','.47')]:
 c,j,cap,cnext,m=map(q,[c,j,cap,cnext,m]);T=Tbound(ds,amin,As,c,j)
 assert T<cap and q('.22306')+rt(cap/m)<cnext
 print('R299 T bootstrap',float(c),float(T))
for c,T,cap,jcap in [('1.12','.354','.390','.320'),('1.05','.315','.371','.315')]:
 c,T,cap,jcap=map(q,[c,T,cap,jcap]);jt,mm=mu(q('.22306'),T,1/(1-P*c),q('.659'),Q0=q('.94155'))
 assert mm<cap and joint(cap,q('.659'),P*q('.22306'))<jcap
 print('R299 center',float(c),float(jt),float(mm))
assert joint(q(1),q('.659'),P*q('.22306'))<q('.410')
assert 1/(2+(P*q('.22306')+P*P*q('1.416')*q('.315'))/(1-P*q('1.12')))>q('.47')
assert (1-P*q('.22306'))**2*(1+q('.47')*l*l)**2>q('.94')

# Shared consequences, direct independent substitutions.
for name,cn,cz,j,La,rv,TL,LD,pressure in [('R297','.64','.70','.320','.0176','1.004','1.225','.0835','.423'),('R299','.682','.74','.315','.0223','1.034','1.241','.0845','.433')]:
 cn,cz,j,La,rv,TL,LD,pressure=map(q,[cn,cz,j,La,rv,TL,LD,pressure])
 assert recip(cn,La)<rv and 1/(1-cz*P)<TL
 ratio=q('.604')/(1-j/(1-cz*P));assert ratio<(q('.994') if name=='R297' else q('.992'))
 assert q('.604')*P*P/(1-cz*P-j)<LD
 omhi=q('.715') if name=='R297' else q('.720')
 press=max((P+om)/(1+om*(1-cz*P)/((1+cz)*P)) for om in [q('.690'),omhi]);assert press<pressure
 print(name,'reciprocal/TtoD/pressure',*[float(z) for z in [recip(cn,La),ratio,press]])
for h,v in zip(['1.375','1.355','1.340','1.328','1.315'],['.252','.262','.271','.278','.285']):assert width(q(h),q(v),q('.64'))<q('.990')
for h,v in zip(['1.30','1.294','1.287','1.28'],['.294','.298','.301','.305']):assert width(q(h),q(v),q('.682'))<q('.998')
assert width(q('1.27'),q('.309'),q('.676'))<q('.983') and recip(q('.676'),q('.01649'))<q('1.026')
for sig,N,ss,G,F,loss,lambda1 in [('.634','.285','.830','.0176','.491','.00612','.16'),('.611','.305','.810','.02209','.503','.00820','.17'),('.582','.309','.809','.01820','.505','.0081','.17')]:
 sig,N,ss,G,F,loss,lambda1=map(q,[sig,N,ss,G,F,loss,lambda1])
 assert P*rt(N/(ss-P*P*N/sig**2))<lambda1
 bound=P*P/(ss*sig*sig)*(G+lambda1**2*F/(4*l));assert bound<loss
 print('Odd projection loss',float(sig),float(bound))
assert width(q('.85'),q('.51'),q('1.30'))<q('.853')
assert q('.93') and q('.226')*P<1
print('All width, reciprocal and spectral interface scalars pass')

# Aperture ceilings and consequent moving-frame inputs.
for d,A,Sc,Dc in zip(range(20,25),['.2386','.2354','.2324','.2288','.2259'],['3.534','4.067','4.613','5.044','5.565'],['.202','.226','.250','.265','.284']):
 A,Sc,Dc=map(q,[A,Sc,Dc]);assert d+P/A-1/A**2<Sc and d*A*A+P*A-1<Dc
for d,A,mc in zip(range(25,29),['.22306','.21952','.21619','.21296'],['1.24390','1.25292','1.26193','1.26986']):assert d*q(A)**2<q(mc)
for As,amin,ns,Gs,ms,Mus,cn,ss in [
 (['.2386','.2354','.2324','.2288','.2259'],['.2171','.2120','.2073','.2028','.1987'],['.252','.262','.271','.278','.285'],['.0119','.0135','.0150','.0163','.0176'],['.523','.530','.537','.545','.552'],['2.158','2.243','2.323','2.397','2.468'],'.64','.830'),
 (['.22306','.21952','.21619','.21296'],['.1948','.1911','.1876','.1843'],['.294','.298','.301','.305'],['.01908','.02013','.02114','.02209'],['.559','.568','.576','.585'],None,'.682','.810')]:
 for i,(A,am,n,G,m) in enumerate(zip(As,amin,ns,Gs,ms)):
  A,am,n,G,m=map(q,[A,am,n,G,m]);fu=(rt(4*n*(1-n)+P*P*n*n)+P*n)/2
  assert (l/A)/(2+P*A+G)>m and 1-(1-l/q(cn))*n>q(ss)
  if Mus is not None:assert fu/am<q(Mus[i])
assert 1/(1-P*P/4)<q('1.018')
jt,mm=mu(q('.2386'),q('.269'),q('1.225'),q('.634'));assert mm<q('.368')
T=q('.604')*(q('.300')+q('.212')*P)/(1-q('.857')*q('.337'));assert T<q('.30196')
jt,mm=mu(q('.212'),q('.304'),q('.857'),q('.732'),rad=q('.9444'),Q0=q('.9444'))
assert jt<q('7.225') and mm<q('.340') and joint(q('.340'),q('.732'),q('.056'))<q('.31703')
assert q('.604')/(1-q('.318')*q('.857'))<q('.831')
assert q('.831')*q('.857')<q('.713') and P*P*q('.713')<q('.049')
assert q('.049')*q('.3365')<q('.01649')
assert 1-(1-l/q('.676'))*q('.309')>q('.809')
assert l/(q('.20931')*(2+P*q('.20931')+q('.02414')))>q('.595')
for d,A in [(25,'.226'),(26,'.224'),(27,'.222'),(28,'.221')]:
 A=q(A);D=d*A*A+P*A-1
 assert P*A+q('.55')*A*A*D<q('.070') and P*A+A*A*D<q('.080')
a=q('.21296');delta=q('.2581')-a
assert P*a+(P+q('.715'))*delta-q('.93')*q('.715')*delta*delta<q('.101')
b=q('.2615');bk=q('.26194185')
assert 3*b-b*b/2+q('.25807000')-3*bk+bk*bk/2<q('.2569')
assert q('.21296')*q('.85')>q('.18') and q('.2259')*q('1.12')>q('.25')
print('All aperture, Gram, center and covariance corollaries pass')
assert q(4)/3>0
assert (q(4)/3)**4*(q(2)/3)*(2+q('.2581')*q(4)/3)/16<q('.328')
assert q('1.6')**4*q('.4')/8<q('.328')
print('Unshifted paired covariance .328 passes both arms')
