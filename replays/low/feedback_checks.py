"""Independent high-precision numerical check of scalar contraction interfaces.
These are diagnostic substitutions, not interval certificates for transcendental inputs.
"""
import mpmath as mp
mp.mp.dps=70
Q=mp.mpf
def M(*xs): return list(map(lambda x:Q(str(x)),xs))
B=Q('.15')
rows=[M(1.43,.2145,.277,.154,1.563,.819,1.010,3.920,5.140,.610),
      M(1.11,.153,.069,.252,.942,.559,.777,2.560,3.010,.480),
      M(.614,.070,.044,.405,.744,.446,.680,2.085,2.245,.362),
      M(.488,.047,.035,.496,.700,.420,.654,1.920,2,.320),
      M(.453,.041,.0325,.525,.692,.416,.651,1.885,1.960,.310)]
D,t=Q(1),Q('1.18'); kap=None; gamma=None
for idx,row in enumerate(rows):
    ww,u,ze,ell,ga,la,tt,YY,kk,DD=row
    g=[Q('.492'),Q('.494'),Q('.495'),Q('.495'),Q('.495')][idx]
    C=Q('.127') if idx<2 else Q('.125')
    e=B*B*kap if kap else None
    ws=B+mp.sqrt(min(Q('.785'),t*D)/Q('.480'))
    if kap:
        d1=gamma-g+(2-g)*e; cs=D*e
        rho1=B+(Q('1.83')*B*D*d1)**(Q(1)/3)
        rho=B+((1+rho1*rho1)/(1-cs)*B*D*d1)**(Q(1)/3)
        wtest=max(g*B+cs/(g*B),rho+cs/rho)/(1-cs)
        utest=B*min(ww,ww+g*B-ww*g/gamma*(1-e/(g*g*(1-cs))))
        assert ww>wtest and u>=utest
    else: assert ww>ws
    if idx<2: elltest=(1-u-ze)/((1+B/Q('.586'))*(1+Q('1.13')*ws))
    else:
        assert gamma*D/Q('.489')>u/(Q('1.13')*B)
        elltest=(1-u-ze/2)**2/((1+B/Q('.586'))*(1-u+Q('1.13')*(u/B+B*gamma*D/Q('.489'))))
    assert ell<elltest
    A=(1-C/2)*(1-u-ze); H=(1-C/2)*(1-u)-C/2
    zs=4*A/(3*A+mp.sqrt(9*A*A+8*A*(H-A)))
    gatest=1/(2*A*H); latest=2*zs*zs*(1-zs)/(A+(H-A)*zs)**2
    ttest=mp.sqrt(ga/2)*(1+C*mp.sqrt(t)+C*C*t/8)
    assert ga>gatest and la>latest and tt>ttest
    J=Q('2.066')*tt; h=la+mp.sqrt(Q('.295')*la/Q('.977'))
    HH=(tt+B*mp.sqrt(la*J))/Q('.977')
    jj=(mp.sqrt(J/2)+B*(1+D*HH)*mp.sqrt(la/2))**2+D*HH*HH
    Yp=(Q('2.611')*tt+B*(Q('1.65')*jj+h)+B*B*HH+B*B*YY)/2
    d0=D/(1+D)
    Z0=1+B*B*D*(2*HH+jj); Z1=d0+B*B*D*(2*d0*HH+jj)
    Ytest=Yp+la*Z0/2+2*mp.sqrt(la*Yp*Z1/2)+B*(mp.sqrt(la*J)+B*la)
    assert YY>Ytest
    den=1-min(B*ww+B*B,Q('2.09')*e*D) if kap else 1-B*ww-B*B
    assert kk>YY/den
    ep=B*B*kk; qq=ga-g+(2-g)*ep
    if idx:
        assert (g-ep)**2>ell*qq*qq
        dtest=(1-g)*qq/((g-ep)**2+(g+ell*ga)*qq)
    else: dtest=(1-g)/(g+ell*(g-(2-g)*ep)+2*(g-ep)*mp.sqrt(ell))
    assert DD>dtest
    print('S13',idx+1,'gamma lambda t Y D margins',*[float(v) for v in [ga-gatest,la-latest,tt-ttest,YY-Ytest,DD-dtest]])
    D,t,kap,gamma=DD,tt,kk,ga

# Final and broad exterior support joins, T256 and T256a.
assert Q('.9798')-Q('.16')*Q('.865')>Q('.841')
delta=Q('.692')-Q('.495')+(2-Q('.495'))*Q('.0441')
assert delta<Q('.263371')
Dmax=delta*(Q('.75')-Q('.495'))/((Q('.495')-Q('.75')*Q('.0441'))**2+Q('.495')*delta)
assert Dmax<Q('.196')
H=Q('.196')*(Q('.651')+Q('.15')*(Q('.226')*Q('.416')+Q('.330')*Q('.705')+Q('.120')*Q('.85'))/Q('.1375'))
assert H<Q('.220') and Q('.9798')-H>Q('.75')
print('T256/T256a exterior support joins: PASS; D upper',float(Dmax),'H/b',float(H))

# T257: maximize the displayed quadratic in the angular coordinate, at
# the exact affine-v and convex-b endpoints specified in the argument.
for rho,A,L,C,eta0,eta1 in [M(1.29,.0415,.0911,.127,.061,.047),M(1.29,.0447,.0864,.125,.042,.042),M(.65,.0496,.087,.118,.042,.042)]:
    c2=A-B*B*Q('.736')/(4*L)
    c1=B*B*Q('.083')*mp.sqrt(rho/Q('.977'))/(4*L)
    c0=B*B*(Q('.736')+Q('.083')*rho)/(4*L)
    choices=[c0,c0+c1+c2]
    if c2<0 and 0<-c1/(2*c2)<1: choices.append(c0-c1*c1/(4*c2))
    ang=max(choices)
    scores=[ang+Q('.1095')**2/(4*A),ang+L/2+eta1*mp.sqrt(rho)/2,A+L/2+eta0*mp.sqrt(rho)/2]
    assert max(scores)<C
    print('T257 C',float(C),'max endpoint debit',float(max(scores)))

# The two explicit elementary Gaussian integrals in T134; independent
# high-precision diagnostics of its quoted brackets (not rigorous quadrature).
def ff(c): return mp.exp(c*c/4)*mp.sqrt(mp.pi)*mp.erfc(c/2)/2
F38=ff(Q('.38')); F114=ff(Q('1.14'))
assert Q('.72416481')<F38<Q('.72416483')
assert Q('.51533178')<F114<Q('.51533180')
GG=(1-Q('1.14')*F114)/2; HH=(F114-Q('1.14')*GG)/2
TT=F38-F114-Q('.76')*GG
omega=(2*TT-Q('.76')**2*HH)/(Q('.76')*TT)
assert omega>Q('.586')
M0=Q(1)/6+B*mp.sqrt(mp.pi)/8
deriv=Q('.6907')*(Q(1)/6-mp.sqrt(mp.pi)*B/12-5*B*B/6+Q('.37')*M0)
assert deriv>Q('.1375')
print('T134 omega lower diagnostic',float(omega),'T256 derivative lower',float(deriv))
