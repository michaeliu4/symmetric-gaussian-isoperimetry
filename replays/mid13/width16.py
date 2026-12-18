from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
def rt(x,up=True):
 den=10**30;return F(isqrt(x.numerator*den*den//x.denominator)+int(up),den)
l,P=q('.25083'),q('.25342')
def width(h,N,cn=q('.73')):
 t=h*h;term=q(1);fs=term
 for j in range(1,11):term*=t/(2*j+1);fs+=term
 fs+=2*term*t/23
 return N*(1+(t-l/cn)*fs)+3*P*P*(fs-1)**2/(16*t)
rows=[(18,'.175','1.530','.35839','.43441','.24290'),(19,'.198','1.475','.37413','.46650','.23970'),(20,'.217','1.435','.38556','.49241','.23671'),(21,'.233','1.400','.39418','.51393','.23385'),(22,'.247','1.375','.40103','.53258','.23114'),(23,'.260','1.350','.40685','.54980','.22862'),(24,'.271','1.330','.41138','.56432','.22610'),(25,'.281','1.310','.41521','.57748','.22369')]
for n,N,h,m,c,a in rows:
 N,h,m,c,a=map(q,[N,h,m,c,a]);mb=(rt(4*N*(1-N)+q('.254')**2*N*N,False)-q('.254')*N)/2
 assert mb>m and mb/(1-N)>c
 H=1/a-q('.25')
 lowT=m*(c-a)**2/(q('.254')*(1-m/H))
 lowW=m*(c-a)**2/((1+c)*(1-m*(1+c)/((1+a)*H)))
 gapT=lowT-q('.88')*((n-1)*a*a+q('.254')*a-1)
 gapW=q('.7015')*lowW+a-q('.25')
 assert gapT>0 and gapW>0 and width(h,N)<1
 print('R279',n,'Tgap/Wgap/width',*[float(x) for x in [gapT,gapW,width(h,N)]])
assert width(q('1.195'),q('.356'))<q('.995')
# Perspective-transfer algebraic safety margins.
assert q('.059625')-q('.40')**2/(4*q('.759'))>0
assert q('.442')*q('.678')<q('1.58')*q('.19')
assert (q('.5')+q('.024')/q('.126'))/(q('3.68')-q('.5'))<q('.22')

# n17 input packet S98zzza §§1–2; retain its sharper S<1/1.529
# when bounding M rather than the deliberately weakened S<.656.
G=q('2.0668')
assert 1/G+(2/G-1+1/q('1.05'))*(q('.25')/G)**2/q('1.017')>q('.497')
den=2-(q('1.05')+2)/16
assert (q('2.1')+q('.0625'))/den<q('1.196') and q('6.27')/den<q('3.466')
w=(q('.497')-q('.445')*q('1.196')/16)/(1+q('.497')/4)
z=(q('.497')+q('.445')*q('3.466'))/(16*(1+q('.497')/4))
assert w>q('.41') and z<q('.115')
t=rt(1-q('.0635'),False);assert t*(t+1-q('.0635'))>q('1.84')
assert q('1.84')*q('.597')*q('.41')/(P+q('.597'))>q('.529')
assert q('1.84')*(q('.2419')-q('.76')*q('.115'))/(P+q('.76'))>q('.278')
S=1/q('1.529');ls=q('.875')/(q('1.529')+q('.278')*q('.875'))
assert S<q('.656') and ls<q('.494') and ls/256<q('.00194') and q('.88')*q('.656')/16<q('.0361')
assert (rt(q('1.017'))+rt(q('.656')))**2/16<q('.208')
assert 1+rt(S)+q('.05')*q('.208')<q('1.82')
sigmalower=1+(q('.344')/q('.93125')+(1-q('1.94')/q('.93125'))*q('1.82'))/16
assert sigmalower>q('.898')
# Simpler dimension-independent width ODE replaces the exponential display.
assert width(q('1.34'),q('.208'))<1 and q('1.34')*q('.2419')>q('.32')
assert q('.477')*(q('.526')-q('.25'))**2>q('.0361')
Gamma=P*P*q('.0361')/((1-q('.526')*P)*(1-q('.0635'))**2)
assert Gamma<q('.003067')
J=2*Gamma/(1-rt(q('.526')*P/(2*q('.999'))))**2
assert J<q('.0114')
print('n17 S/lS/Sigma/width/Gamma/J',*[float(x) for x in [S,ls,sigmalower,width(q('1.34'),q('.208')),Gamma,J]])
