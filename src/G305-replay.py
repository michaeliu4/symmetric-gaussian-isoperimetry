# Python 3. Exact checks by univariate multiplication, using only fractions.
from fractions import Fraction as F
from math import comb
from itertools import product
import re
# All decimal literals below are rationals; no binary float enters a sign.
def poly(z,jj,i,dr,l):
    if jj:
        mu,d,q,tau=F('.55'),F('.55'),F('.24'),F('.095')
    else:
        mu,d,q,tau=0,F('.28'),F('.265'),F('.135')
    j=F('.31'); g=F('.495'); b=F('.18'); B=F('.0324')
    D=z*z; d0=z-F('.42')*z**3
    r0=F('.424')*D+F('.60')*D**2
    r=(r0+F('.03')*i if jj else (F('.129') if i else r0+F('.03')))
    k=F('.590')+F('.275')*r+F('.321')*D+F('.760')*d0-(F('1.63')+F('1.3')*F('.91')*z)*(F('.29')-l)
    e=B*k; u=F('.505')*e-F('.5')*dr; gamma=g+r-F('1.505')*e+dr
    V=F('.092')+F('.38')*r+F('.370')*D
    N=g*g*B+F('.18')*F('.385')*r+F('.18')*F('.205')*dr+e*(V*V+F('1.05')*B*D-F('.545')*B)
    N1=F('.095')+F('.39')*r+F('.21')*dr
    Z=F('1.752')+F('.973')*r+F('.422')*D+F('1.518')*d0+F('1.10')*l-(F('.18')+F('2.6')*d0)*(F('.29')-l)-2*(k+gamma-l)
    cost=B*(F('.505')+F('.28')*D)*(gamma-l)
    ax=F('1.33')*(1-2*D)*(r-r0)+F('.00058')-F('1.48')*(F('.44')*u-F('.0484')*e)
    M=F('.256')*dr+B*(F('.056')+F('.28')*D)*(gamma-l)+F('.00016')+F('.00056')*D+F('.09')*(F('.087')*Z+ax/F('.348')+F('2.1')*F('.095')*(F('1.1')*r+F('.024')*z)+F('.179')*(F('.495')+F('1.53')*r)*z)
    w=mu*(M-u)+(1-mu)*cost
    s=F('.25')-g/2+F('.5')*g*e-r/2+N+u+2*w-l*B*(F('.610')-F('.5')*D)+F('.0007')+F('.009')*z+F('.015')*r-F('.011')*(F('.29')-l)*z
    W=F('.052')+F('.52')*r+F('.20')*D
    t=2*d+q; o=d+q; m=F('.509')+F('.29')*D; m0=1+t*B
    inf=(m0+F('.185'))*(V+F('.104')*D)+2*b*t*V*V
    a1=(1+tau)*F('1.032'); a2=(1+1/tau)*F('.25')
    S0=s-d*2*w+q*(N-B*gamma/2)+F('.5')*t*t*B*V*V*(gamma-l)+F('.5')*(d**2+o**2)*W*W
    ca=a1*(-o+F('.5')*t*t*(B+D)+F('.032')*o*o)+a2*(m0*m0*m-2*q*m0)
    cb=a1*(q*b*F('.069')/2+t*t*F('.069')*V+b*t*o*V*N1)+a2*(F('.69')*F('.069')*inf*m0+2*b*t*(m0*m-q)*V*N1)
    cc=a2*((b*t*V*N1)**2*m+F('.69')*F('.069')*inf*(b*t*V*N1))
    es=a1*S0+a2*q*q*W*W+cc
    T=320*(F('.5')*es+j*j/32+(2+j)**2*(l*F('.5')*B)/32-j/8*(gamma-F('.5')-2*s+B*l))
    L=F('6.358')-F('42.617')*r+F('3.54')*D
    return -ca*(L-T)-40*cb**2

def check(jj,i,dr,l):
    n=20; a=[poly(F(9*k,20*n),jj,i,dr,l) for k in range(n+2)]
    powers=[F(0)]*(n+1); base=[F(1)]
    for j in range(n+1):
        for k,v in enumerate(base): powers[k]+=a[0]*v
        base=[(n*(base[k-1] if k else 0)-j*(base[k] if k<=j else 0))/F(j+1) for k in range(j+2)]
        a=[y-x for x,y in zip(a,a[1:])]
    assert not a[0]
    for m in [20]:
        coeff=[sum(powers[k]*F(comb(h,k),comb(m,k)) for k in range(min(n,h)+1)) for h in range(m+1)]
        assert min(coeff)>F('.05368')
        return (m,float(min(coeff)))
    return ('FAIL',float(min(coeff)))
for row in product([0,1],[0,1],[0,F('.129')],[0,F('.29')]):
    print(*row,*check(*row))
