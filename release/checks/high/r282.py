"""Test the corrected R282 polynomial and its junction with the n=22 frame."""
from fractions import Fraction as F
from math import comb

def test_value(t):
    u=F("1.375")
    d=21
    x=F(".000125")
    delta=F(".00038")
    h=F(".6")
    k=(F(".454")*t-F("2.4"))*(1-t/F(24))**2-(F(".0028")+delta*(1+F(".546")/2))*t**2
    D2=F(14,15)-delta*t**2/(h*u**2)
    Y=((u-F(".254"))**2/d+u**2/d**2-x*u*u*t/h)*t*t*D2-(u*t/d+F(".4")*u+F(".0635")*delta*t*t)**2
    P=(k+x*t**3/h-h)*t*D2+Y
    return Y,P

def coefficients(i,degree,lo,hi):
    # On [lo,hi], recover ordinary powers by Newton forward differences
    # at integer points of the affine parameter. Convert to Bernstein form.
    values=[test_value(F(lo)+(hi-lo)*F(j))[i] for j in range(degree+2)]
    series=[F(0)]*(degree+1)
    factor=[F(1)]
    for j in range(degree+1):
        for k,c in enumerate(factor):series[k]+=c*values[0]
        factor=[(a-j*b)/(j+1) for a,b in zip([0]+factor,factor+[F(0)])]
        values=[v-u for u,v in zip(values,values[1:])]
    assert values==[0]
    return [sum(series[k]*comb(j,k)/comb(degree,k) for k in range(j+1)) for j in range(degree+1)]

for l,h,A,B in [(8,20,'2.40','1.26'),(20,47,'5.93','13.51')]:
    for i,d,price in [(0,5,A),(1,6,B)]:
        c=coefficients(i,d,l,h)
        raw=[x*comb(d,j) for j,x in enumerate(c)]
        assert min(raw)>F(price) and min(c)>0
        print(l,h,'YP'[i], 'scaled min', min(raw),float(min(raw)),'Bernstein min', float(min(c)))
b=F('.25342')
lam=F('1.546')
q=(b*b*F('.0118')+b*F('.14')**2*F('.465')/4)/((lam-1)**2*(lam-F('.86'))*F('.837'))
print('squared low-mode fraction upper bound',q,float(q))
assert q<F('.007835331')
