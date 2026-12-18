"""Independent exact Gaussian tail, mode and propagated error budgets, n=15--47."""
from fractions import Fraction as F
from math import prod
def exp_lower(x,N):
    x=F(x);t=F(1);s=t
    for k in range(1,N+1): t=t*x/k;s+=t
    return s
cmax=F('.797885')
max_tail=F(0)
for n in range(15,48):
    alpha=(cmax if n%2 else F(1))/prod(range(n-2,0,-2))
    mode2=alpha**2*n**n/exp_lower(n,240)
    assert mode2<F('3.86')**2,n
    assert mode2<n-1,n  # rho mode <= L mode/sqrt(n-1) < 1
    tail=alpha*F('14.5')**n/exp_lower(F(841,8),400)
    max_tail=max(max_tail,tail)
    assert tail<F('2.68e-20'),n
    # Tail probability <= L(r)/(r^2-n), by logarithmic-slope integration.
    assert F('14.5')**2-n>1
    assert alpha*14**n<10**26,n
    assert alpha*2**n/exp_lower(2,60)>F('1e-32'),n
print('All33 modes, far tails, seed prefactors and seed lower bounds passed; maximum tail-L',float(max_tail))

# e^4 < 55: positive series through80 plus geometric tail.
x=F(4);t=F(1);s=t
for k in range(1,81):t=t*x/k;s+=t
assert s+t*x/F(81)/(1-x/F(82))<55
assert F(4*55,4**33)/F(3,4)<F('4e-18')
# Complete radial+angular comparison sensitivity from the explicit text
# bounds, not just a successful coefficient sign.
r=F('47.7');h=F('2.05');d=46
D= r*(1200+4+200+2*47*20)+10000*(d/h+r)+2*10000/h+110000/h+76000
assert D<1300000
grad=3*2*r**4*2500*8/(4*17*h)
div=3*F(19,34)*3*2*1300000*65/F('.65')
assert grad<5*10**9 and div<2*10**9
assert 2*F('1e-17')*2*10**10<F('1e-6')
assert 2*F('1e-17')*4*10**10<F('1e-6')
print('G108/G109 sensitivity budget inequalities passed; D upper',float(D),'gradient',float(grad),'divergence',float(div))

import ast
from pathlib import Path
def rows(name):
    tree=ast.parse(Path(name).read_text())
    return ast.literal_eval(next(v.value for v in tree.body if isinstance(v,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROWS' for t in v.targets)))
def absval(c,s):return sum(abs(x)*s**i for i,x in enumerate(c))
def absder(c,s):return sum(i*abs(x)*s**(i-1) for i,x in enumerate(c) if i)
for row in rows('G107-chi8-ranks-44-47-replay.py'):
    n,b0,b1,h,et,C,ze,la,an,coeff,rr=row
    an=[F(str(x)) for x in an];s=F('3.35');rsp=F('2.13')
    la=F(str(la))
    assert la/(la-1)<F('1.34') and F(coeff[-5],10**14)<F('1.4')
    assert max(map(abs,coeff))<=29*10**13
    assert abs(an[0])+abs(an[-1])<F('1.1')
    assert abs(an[1])+abs(an[-1])/n<F('1.1')
    assert abs(an[-1])*F('.4')/n<F('.0038')
    ph=an[2:9];Ps=[F(0)]+an[9:14];py=an[14:19]
    assert abs(an[0])+4*abs(an[1])+absval(ph,s)<26
    assert 4*abs(an[0])+abs(an[1])*(2*n+2)*F('3.86')+rsp*absder(ph,s)<100
    assert absval(Ps,s)<F('.35') and F('.76')*absder(Ps,s)<F('.30')
    assert absval(py,s)<F('.0101') and F('.76')*absder(py,s)<F('.0063')
    assert abs(an[0])+abs(an[1])*(n+F('47.7')**2)<10
print('All four G107 angular-size and data-derivative inputs passed')

thresholds=list(map(F,['52','.39','.066','1.1','.022','.008','10','.11','.15','1.72','.038','.016']))
maxs=[F(0)]*12
count=0
for name in ['V81A-chi8-ranks-15-18-replay.py','V81B-chi8-ranks-19-20-replay.py']:
    for n,b0,b1,h,et,C,ze,la,an,coeff,rr in rows(name):
        an=[F(str(x)) for x in an];la=F(str(la))
        assert abs(an[0])<F('.60') and abs(an[1])<F('.03') and abs(an[-2])<F('.08') and abs(an[-1])<F('.38')
        assert la/(la-1)<F('1.30') and max(map(abs,coeff))<160*10**12
        fs=[(an[2:9],0),([F(0)]+an[9:14],0),(an[14:19],4),(an[19:23],3),(an[23:27],4),(an[27:31],6)]
        cap=F(['23.9','24.9','25.9','26.8','27.7','28.6'][n-15])
        l=F(2)
        while l<cap:
            r=min(l+F(1,4),cap);s=max(abs(4*(x-F('4.5'))/(x+4)) for x in [l,r]);tau=F('8.5')/(l+4);sp=34/(l+4)**2
            vals=[];ders=[]
            for c,k in fs:
                v=absval(c,s);dd=sp*absder(c,s)
                vals.append(v*tau**k);ders.append(dd*tau**k+(k*v*tau**(k+1)/F('8.5') if k else 0))
            maxs=[max(a,b) for a,b in zip(maxs,vals+ders)];l=r
        count+=1
assert count==39 and all(a<b for a,b in zip(maxs,thresholds)),maxs
print('All39 V81 angular coefficient/derivative bounds passed; maxima',*[float(x) for x in maxs])
