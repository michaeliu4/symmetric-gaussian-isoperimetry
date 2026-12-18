"""Independent exact checks of the k=13 specializations and finite seams.
Written for this audit; no imports from the proof's replay programs.
"""
from fractions import Fraction as F
from math import isqrt
import sympy as s
Q=s.Rational
w,x,a=s.symbols('w x a')
k=Q(7,5)
for U,h in [('0.282','0.489'),('0.35','0.450'),('0.40','0.425'),('0.50','0.365')]:
    U,h=Q(U),Q(h)
    P=4*k-(1-k*a/6)*w-2*k*w**2+(2-k*a)*w**3+a*(1-k*a/3)*w**4-U*w*(w+k)/(1+a*w/3)
    # P_aa consists of two nonpositive terms for a,w >= 0.
    assert s.simplify(s.diff(P,a,2)+2*k*w**4/3+2*U*w**3*(w+k)/(9*(1+a*w/3)**3))==0
    margins=[]
    for endpoint in [0,U]:
        poly=s.Poly(s.cancel((P-6*h)*(1+a*w/3)).subs(a,endpoint),w)
        n=poly.degree()
        for expr in [poly.as_expr().subs(w,Q(5,4)+x),s.cancel((1+x)**n*poly.as_expr().subs(w,Q(5,4)/(1+x)))]:
            c=s.Poly(expr,x)
            A,B,C=[c.nth(i) for i in range(3)]
            assert A>0 and all(c.nth(i)>0 for i in range(2,n+1))
            margin=4*A*C-B*B
            assert margin>0
            margins.append(float(margin))
    print('G283 endpoint polynomials',U,margins)

def rt(v):
    """rational outward enclosure of sqrt(v)."""
    v=F(v); den=10**30;n=isqrt(v.numerator*den*den//v.denominator)
    lo=F(n,den);hi=F(n+1,den)
    assert lo*lo<=v<=hi*hi
    return lo,hi

l,U,c=map(F,['.27842','.28194','.26684'])
def alpha(D,d):
    lo,hi=rt(l*l+4*d*(1+D))
    return (lo-l)/(2*d),(hi-l)/(2*d)

d0=lambda a:F('.11408')+F('.1643')*l-F('.0475')*(a+F('.27717'))
response=2*U*F('.096542')/((1-l*F('.1983'))*d0(F('.1983')))
assert response<F('.41985')<F('.4202')
assert F('.425')>F('.0475')/F('.134')
print('G283 response endpoint',float(response))

for D,support in [('.079','.398'),('.082','.34'),('.087','.26')]:
    D,support=F(D),F(support)
    exterior_lower=(c-alpha(D,16)[1])/D
    exterior_upper=F('.11485')+F('.20689')*support
    assert exterior_lower>exterior_upper
    print('G281 displacement contradiction',float(D),float(exterior_lower),float(exterior_upper))

D0,Dm,D1=map(F,['.104','.139','.145'])
assert alpha(D0,17)[1]<F('.246779')
assert c-F('.191759')*D0>alpha(D0,17)[1]
support_at_end=(c-alpha(Dm,17)[1]-F('.11489')*Dm)/F('.19710')
slope_upper=-(1/rt(l*l+68*(1+Dm))[1]+F('.11489'))/F('.19710')
line_slope=-F('.385')*D0/(Dm-D0)
assert support_at_end>0 and slope_upper<line_slope
assert c-F('.191759')*D1>F('.2389')
assert 19*F('.2389')**2+l*F('.2389')>1+D1
assert alpha(D1,17)[1]<F('.2515')
print('R230 support endpoint/slope',float(support_at_end),float(slope_upper),float(line_slope))

# Physical rectangle endpoint coverage. D denotes tangential radial defect here.
assert F('.359')**2-F('1.169')>F('-1.041')
assert F('1.169')-F('.28')<F('.943')**2<F('.95')**2
assert F('1.169')+F('1.30')<F('1.572')**2<F('1.58')**2
assert F('1.169')+F('.35')<F('1.348')**2
# All internal joins (.83, -.28, .35, .5, 1.015, 1.15, 1.30) are included on both sides.
# Taper meets at 13/10 and only its first derivative enters the integration by parts.
assert F(10,13)**4*F(13,10)**5==F(13,10)
assert F('.17')-F('.37')*F(4,27)*F(10,7)**3>0
assert F('.40104')-F('.01988')/F('.37')>F('.3473')
print('S99t/V243 physical endpoints and tail denominators pass')

# Independent exact degree verification for the interpolation-only tail replay.
z,p=s.symbols('z p')
r=z+Q('.25');r1=z+Q('.277');m=Q('2.918')-Q('1.98')*z*z/r1**2
d=1+z*(Q('1.169')-p*p);rtbound=(d+4*z)/4;t=Q('.3473')*p+Q('.07099')
v=(Q('5.531')-Q('.236')/p)*(z*(1-p*p*z*z/r**2))**2
v+=p**4*((Q('4.425')-Q('.241')/p)-Q('.68')*z*d)-Q('.014')*p*p
v-=Q('1.095')*z*rtbound+Q('.099')*p*d*z/t
v-=(Q('1.224')*p**4*d*z**7/r**6+Q('2.544')*p*p*m*z*rtbound+p**6*m*m*z*z)/Q('4.6')
tail=s.cancel(p*v*t*r**6*r1**4)
num,den=s.fraction(tail)
assert not den.free_symbols
degrees=s.Poly(num,z,p).degree_list()
print('S99t tail actual bidegrees; interpolation uses (14,10)',degrees)
assert degrees[0]<=14 and degrees[1]<=10

# T235 trace feedback, reciprocal aperture and frame bounds, independently
# transcribed from the analytic formulas R221/R297, V202/V206.
P=U; A=F('.27717'); a0=F('.255'); r=F('.46')*l; sig=F('.690'); eta=F('.909')
for vals in [('.757','.1479','.5985','.01741','.06204','.2048','.00920','.248','.5592','.5842'),('.585','.2381','.5785','.01491','.05844','.1871','.00845','.240','.5467','.5686')]:
    cc,h,z,h1,be,ga,G0,v,c0,c1=map(F,vals)
    alpha=(1-P*cc)*(1-P*r)/((1+cc)*(1+r))
    H1=l*(1+l)*r*cc/((1+cc)*(1+r))
    HH=eta*alpha-H1*(A/r)**2*(1+1/sig)
    ZZ=alpha-H1+l/F('.730')-HH
    beta=F('.558')*P*P/(eta*(1-P*cc))
    gamma=F('.218')/(eta*(1-P*cc))-(1-eta)/eta
    assert HH>h and ZZ>z and H1>h1 and beta<be and gamma<ga
    Dc=G0/be
    amin=(rt(P*P+60*(1+Dc))[0]-P)/30
    margin=h*G0+h1*Dc-F('.398')*(A-amin)
    assert margin>0
    assert h1-z*be/ga<F('-.16')
    flo,fhi=rt(4*v*(1-v)+P*P*v*v);flo=(flo+P*v)/2;fhi=(fhi+P*v)/2
    ev=l*(v-A*fhi)**2/(fhi*(1-a0*flo))
    assert ev>G0
    for j,cj in [(0,c0),(1,c1)]:
        Cj=max(r/(1-v+l*r)+G0/r*(1/sig+j/(1-P*cc)),fhi/(1-v+l*fhi)+G0/flo*(1/sig+j/(1-P*cc)))
        assert Cj<cj
    print('T235 feedback row',float(cc),'trace margin',float(margin),'normal margin',float(ev-G0))

amin169=(rt(P*P+60*(1+F('.169')))[0]-P)/30
assert F('.01741')*F('.169')>F('.398')*(A-amin169)
amin122=(rt(P*P+60*(1+F('.122')))[0]-P)/30
assert F('.746')*F('.0041')+F('.0174')*F('.122')>F('.398')*(A-amin122)
assert F('.033')*F('.122')<F('.0041')
denroot=rt(F('.547')*P/(2-F('.0041')))[1]
wstar=F('.00845')/(2*(1-F('.0041')/2)*(1-denroot)**2)
assert wstar<F('.0082')
assert F('1.690')-P*P*F('.00845')/(sig*sig*F('.882'))>F('1.688')
assert 1-F('.240')*(1-l/F('.547'))>F('.882')
assert 1-P*P/4>F('.980')
assert 1/F('.98308')>F('1.017') and P/a0<F('1.106')
assert F('.398')/(F('.2381')*F('.02959')+F('.01491'))<F('18.14')
print('T235 reciprocal and V243 aperture signs pass')

h=F('1.42');tt=h*h;term=F(1);fs=term
for j in range(1,11):
    term*=tt/(2*j+1);fs+=term
fs+=2*term*tt/23
width=F('.240')*(1+(tt-l/F('.547'))*fs)+3*P*P/(16*tt)*(fs-1)**2
assert width<F('.9870')<1
moment_tail=(F('6.04')*F('.0082'))**6*2111000*(1/F('.359')-1)**2
assert ((1-P*P/4)*F('6.04')-1)**2>4*F('6.04')
moment=F(1)
for j in range(1,9):
    odd=2*j-1;moment*=F(odd)/(1-P*P/(4*odd))
    if j in (2,4,8):
        assert moment<{2:F('3.10'),4:F('112'),8:F('2111000')}[j]
        print('V194 transferred moment',2*j,float(moment))
den7=10**30
root7=int(s.integer_nthroot(moment_tail.numerator*den7**7//moment_tail.denominator,7)[0])+1
moment_bound=F('3.10')+2*rt(112*F('.0082'))[1]+F(root7,den7)
assert moment_bound<F('5.736')
assert F('.093')**4>F('.00205')**2*3*F('5.736')
assert F('.063')**2>F('.00205')*(3-F('1.063')**2)
print('T235 width and reciprocal moment',float(width),float(moment_bound))

X,M,m,ss,c,t0,t1=map(F,['1.922','1.813','.488','.882','.093','.07099','.07815'])
# V206 norm and shifted pencil, using exact upper bound .0082.
assert ((1+2*F('.063'))*X*X+F('.0082')/a0**2)/ss<F('2.21')**2
ashift=F('.785')**2+2*F('1.2545')*F('.0355')+F('.0355')**2
dshift=ashift*a0*a0+(2*F('.0355')-ashift*t1)*a0/F('.547')
assert 2*F('.0355')>ashift*t1 and dshift>F('.05330')
assert ashift/ss*(1+c*c/(ss*dshift))<F('.975')**2
# Accretivity polynomial is checked on the entire half-line by strong convexity.
xx=s.symbols('xx')
poly=Q('.46978')-Q('.08989')*xx+Q('.08833')*xx**2-Q('.00763')*xx**3+Q('.00511')*xx**4
sec=s.Poly(s.diff(poly,xx,2)-Q('.168'),xx)
assert 4*sec.nth(2)*sec.nth(0)-sec.nth(1)**2>0
value=poly.subs(xx,Q('.54'));der=s.diff(poly,xx).subs(xx,Q('.54'))
assert value-der**2/(2*Q('.168'))>Q(1)/Q('2.25')
# Sector disk estimate in V202, with T235 .547/.980 substitutions.
dh=(1/ss-F('.980'))/(2*rt(F('.980')/ss)[0])
xstar=rt(m/(a0/F('.547')-2*m*a0*a0))[0]
delta=(M-m)/(2*rt(m*M)[0])*dh+c*F('.547')/(a0*xstar)*rt(1+dh*dh)[1]
assert delta<F('.2331') and 2*delta**2<F('.11')
print('T235 frame shift/accretivity/sector pass; sector radius',float(delta))

# G280/G281/G282 shell eliminations: use one common residual x and W,
# then optimize 2W-K delta*x via Young before dividing by D_*.
for vals in [('G280','.965','.56','.248','.42','.054','1.58','.171','1','.398','.1937','.2544','.1563'),('G281','.966','.57','.2413','.42','.054','1.58','.171','1','.398','.19272','.25537','.1563'),('G282','.973','.64','.1983','.46','.110','1.60','.176','.942','.390','.15746','.27385','.1450')]:
    name=vals[0];t,hchi,amin,nu,ex,ey,Jcap,ymax,Lcap,almin,bemax,epmin=map(F,vals[1:])
    omega=F('5.98'); C=F('3.26'); rr=C/omega;hh=P*hchi/omega
    zz=(hh+P*nu)**2/(4*rr);jj=2-(2*t*t-1)**2/F('1.65')
    J0=(1-rr)*F('.079')+(omega-1)*F('.25')*P*P+t*hh+zz
    al=(1-rr)*l*amin*F('.90')**2+omega*F('.25')*l*l*jj+2*zz-2*P*ex
    be=2*rr*F('.079')*t+2*hh+nu*P
    ep=rr*(2-F('.079'))-2*P*ey
    assert J0<Jcap and al>almin and be<bemax and ep>epmin and al-be*be/(4*ep)>0
    KK=3-rr;gg=F('.48'); HH=F('.702')*l*gg
    qq=1-P*P*gg-F('.702')*P
    dd=qq-2*P*P*(ymax-gg)-F('.702')*P**3*ymax**2/(F('.588')*gg)
    result=(F('.25')+(1+P*P/8)/(KK*dd)-KK*HH)/(KK*qq-Jcap)
    assert result<Lcap
    print(name,'shell L/D upper',float(result),'joint square margin',float(al-be*be/(4*ep)))
