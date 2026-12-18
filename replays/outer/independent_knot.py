"""Independent directed integer-interval reproduction of the true8/9 knot."""
from pathlib import Path
exec(Path('independent_mills.py').read_text().split('gaps=[]')[0])
def inv(a):
    assert a[0]>0
    return (S*S//a[1],ceildiv(S*S,a[0]))
cstar=sqrt(scale(inv(PI),2))
def chi(n,r):
    r=F(r);x=r*r/2
    ep,_=exp_integral(x)
    cf=scale(cstar,F(1,105)) if n==9 else point(F(1,48))
    dens=mul(mul(cf,point(r**(n-1))),inv(ep))
    term=point(1);series=scale(term,F(1,n))
    for k in range(1,401):
        term=scale(term,x/k)
        series=add(series,scale(term,F((-1)**k,n+2*k)))
    nxt=scale(term,x/F(401*(n+802)))
    series=(series[0]-nxt[1],series[1]+nxt[1])
    return dens,mul(mul(cf,point(r**n)),series)
R=F('3.011659596728689179279355859120997148643030481633119034475603')
r=F('2.8332103077355073351686317150410117325178939791436433200279551939346776226')
for i in [0,1]:
    dd,mm=chi(9,R+i*F('1e-60'))
    assert point('.56917072221852764')[1]<mm[0]<mm[1]<point('.56917072221852765')[0]
    for sign in [-1,1]:
        d8,m8=chi(8,r+i*F('1e-60')+sign*F('1e-66'))
        cg=scale(sub(m8,mm),sign)
        assert cg[0]>point('5.51e-67')[1]
        dg=sub(dd,d8)
        if i==0: assert dg[1]<point('-3.372e-63')[0] and dg[0]>point('-3.374e-63')[1]
        else: assert dg[0]>point('5.97e-64')[1] and dg[1]<point('5.98e-64')[0]
        print(i,sign,'CDF directed gap lower',cg[0]/S,'density interval',dg[0]/S,dg[1]/S)
print('Independent true8/9 knot brackets passed')
assert 8<r*r<9 and 8<R*R<10
dd,mm=chi(8,F('2.85'))
assert dd[0]>point('.547')[1] and mm[0]>point('.57429375')[1]
assert F(15,8)/F('.547')<F('3.43') and F(16,9)/F('.552')>3
print('Stable radii and branch curvature bounds3<b8_prime<3.43 passed')

# Supporting intercept at the slightly earlier rational mass anchor.
delta=F('.56917072221852765')-F('.56917072')
assert F('.55163528688645725')+F('.3625147929')*delta<F('.55163529')
assert F('.3625147928')-F('3.43')*delta>F('.36251478')
assert F('.29')*F('3.44')<1
print('Rational non-knot intercept/slope and mass-floor arithmetic passed')
