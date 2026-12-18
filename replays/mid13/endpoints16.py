"""Supplementary exact endpoint and rank/reset interface checks. No sampled signs."""
from fractions import Fraction as F
from math import isqrt
def q(x): return F(str(x))
def rt(x,up=True):
 d=10**30
 return F(isqrt(x.numerator*d*d//x.denominator)+int(up),d)
lo,hi=q('.25083'),q('.25342')
def root(N):return (rt(4*N*(1-N)+hi*hi*N*N)+hi*N)/2
def rec(G,L,c=q('.73')):return G/(2*(1-L/2)*(1-rt(c*hi/(2-L)))**2)

# R185 Case II costs before the archived tensor polynomial tests.
assert (1-q('.078'))/(2+q('.078'))**2>q('.213')
for y,g in [('.805','.4887'),('.84','.488')]:
 y,g=q(y),q(g)
 for b in [q('.25'),q('.254')]:assert (1+q('.213')*b*b)/(2+(y+q('.342'))*b*b)>g
assert q('1.9112')*(1-q('.356'))>q('1.230')
assert q('.089')*(q('2.078')*q('.770')**2+2*q('.770')+(1+2*q('.770'))**2/q('1.230'))<q('.75')
assert q('.5')+q('.356')*q('.513')**2+q('.356')/4*q('.770')**2<q('.66')
assert q('.254')**2*q('1.98')/4<q('.037')
Ts=[]
for y,d0 in [('.655','1.310'),('.71','1.310'),('.73','1.316'),('.75','1.318'),('.77','1.318'),('.785','1.318'),('.805','1.314'),('.84','1.304'),('.87','1.291'),('.98614','1.256')]:
 y,d0=q(y),q(d0)
 den=1-q('2.198')/q('5.12')-q('.9222')*(q('.136')+q('.0368')*y)
 T=q('.40')*(d0-1+q('.254')**2*y)/den
 assert den>0 and T<q('.353');Ts.append(T)
print('R185 maximum endpoint T',float(max(Ts)))

# Preliminary R184 rank caps used before R285/R287 improvements.
for d,a,y0,cap,slope in [(23,'.2287','.90','1.207','-1.80'),(24,'.2261','.87','1.256','-1.35'),(25,'.223','.87','1.256','-1.35'),(26,'.2204','.84','1.291','-.95')]:
 a,y0,cap,slope=map(q,[a,y0,cap,slope]);y=a/hi
 gap=d*a*a-(cap+slope*(y-y0));assert gap>0
 print('R184 initial rank gap',d+1,float(gap))

# Final k16 n21..27 moment endpoints. n24/25 incorporate R286;
# n26/27 incorporate R289's improved covariance and normal coefficient.
rows=[
 (21,'.21736','.2374','.04724','.05636','1.056','1.166','0','3.325','.1874','.233','1.40','.304','.511','2.086','.847','.00646','.0103','.01075','.73'),
 (22,'.21226','.2347','.04505','.05509','1.068','1.194','0','3.926','.2163','.247','1.375','.291','.517','2.191','.837','.007553','.0118','.0124','.73'),
 (23,'.21367','.2324','.04565','.05401','1.079','1.187','1.284','4.576','.24711','.260','1.350','.288','.521','2.214','.829','.00850','.01330','.01382','.73'),
 (24,'.20984','.22573','.04403','.05096','1.111','1.208','1.498','4.498','.22915','.271','1.330','.279','.537','2.289','.822','.00949','.01446','.01504','.73'),
 (25,'.20620','.22290','.04251','.04969','1.125','1.230','1.712','5.010','.24892','.281','1.310','.270','.544','2.360','.815','.01043','.01591','.01656','.73'),
 (26,'.20276','.2201','.04111','.04845','1.1396','1.250','1.926','5.509','.26688','.264','1.34','.271','.551','2.346','.844','.00994','.01469','.01420','.610'),
 (27,'.19948','.2174','.03979','.04727','1.1537','1.271','2.14','6.008','.28393','.273','1.327','.264','.557','2.414','.836','.01072','.01586','.01550','.626')]
for row in rows:
 n=row[0];am,A,em,eM,Bm,BM,Sm,SM,DM,N,u,p,m,M,s,L,G,r,c=map(q,row[1:]);d=n-1
 assert am*am>em and A*A<eM and lo/A>Bm and hi/am<BM
 assert d+hi/A-1/A**2<SM and d*A*A+hi*A-1<DM
 assert am*u>p and (lo/A)/(2+hi*A+L)>m
 assert root(N)/am<M and 1-N*(1-lo/c)>s and rec(G,L,c)<r
 if n>=23:
  assert Sm==q('.214')*(n-17)
  assert (d-Sm)*am*am+hi*am<1
 print('endpoint',n,'S,D,Mmax,Sigma,recip',*[float(x) for x in [d+hi/A-1/A**2,d*A*A+hi*A-1,root(N)/am,1-N*(1-lo/c),rec(G,L,c)]])

# n22 R282/S98zzzg consumer with precisely the stronger aperture.
assert root(q('.247'))<q('.465')
Q0=hi*hi*(q('.0118')+q('.14')**2*q('.465')/(4*hi))/((q('1.546')-1)**2*(q('1.546')-q('.86'))*q('.837'))
assert Q0<q('.00784')
print('n22 Fmax, q0',float(root(q('.247'))),float(Q0))

# R194 reset: clip(x,[1/4,1/sqrt(15)]) S0, S0^2+b*x*S0=1.
u=rt(q(1)/15);ul=rt(q(1)/15,False)
assert u-q('.25')<q('.0082') and q('.254')*u/2<q('.0328')
# On the active interval x*S0 increases; at its upper end b>=1/4
# gives S0<=sqrt(15)/4 exactly. Outside, chi is constant and S0 decreases.
Smin=(rt(4+q('.254')**2,False)-q('.254'))/2
assert ul*Smin>q('.2274') and q('.25')-ul*Smin<q('.032')
assert q('.637')**3>q('.2582')>u and 2*q('.637')-q('.2582')<q('1.017')
assert 28-(q(1)/15)/q('.00288')>0
grad=3*q('.0082')*q('1.017')+q(4)/3*q('.0328')**2
assert grad<q('.0266') and q('.0266')/q('1.6825')<q('2.65')*q('.006')
assert q('.254')*q('.032')**2/q('1.6825')<q('2.65')*q('.00012')
print('R194 reset gradient price',float(grad))
