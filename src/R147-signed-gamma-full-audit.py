"""Optional rational replay for Reflections R147–148.  Python 3.9+, no packages."""
from fractions import Fraction as F
from math import comb, factorial as fac

def sq(n, p=2):
    """Outward 12-decimal p-th root enclosure for nonnegative n<10**p."""
    lo, hi, D = 0, 10**13, 10**12
    assert 0 <= n < 10**p
    while hi-lo>1:
        mid = (lo+hi)//2
        if F(mid,D)**p <= n:
            lo = mid
        else:
            hi = mid
    return F(lo,D), F(hi,D)

pl, ph = F('3.14159265358979'), F('3.14159265358980')
# Machin's identity, alternating upper/lower bounds.
def atan(q, n):
    return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n+1))
assert pl < 16*atan(5,13)-4*atan(239,4)
assert ph > 16*atan(5,14)-4*atan(239,5)
norm = (1/sq(2*ph)[1],1/sq(2*pl)[0])
def mom(j, i):
    return F(1,2) if j==0 else norm[i] if j==1 else (j-1)*mom(j-2,i)
def imom(j, t, i):
    # integral from zero to t, t already chosen on desired side i
    return norm[i]*sum((-1)**k*t**(j+2*k+1)/((j+2*k+1)*2**k*fac(k))
                       for k in range(50+i))
def expminus(t, n=11):
    return sum((-t)**j/fac(j) for j in range(n+1))

def neg(H,Z):
    H=max(H,F(1,2))
    al,ah=(v/3 for v in sq(H/2))
    ul, uh = sq(1/ah)[0], sq(1/al)[1]
    r=1/Z
    if uh <= r:
        A=imom(6,ul,0)/18+(imom(2,r,0)-imom(2,uh,1))/H
        A+=(F(1,2)-imom(0,r,1))/(H*Z**2)
    else:
        assert ul >= r
        lo,hi=sq(18/(H*Z**2),6)
        A=imom(6,lo,0)/18+(F(1,2)-imom(0,hi,1))/(H*Z**2)
    vl,vh=min(r,ul),min(r,uh)
    B=(imom(7,vl,0)-ah*imom(9,vh,1))/18
    C=(11*imom(8,vl,0)-18*ah*imom(10,vh,1)+7*al**2*imom(12,vl,0))/216
    return [F('.942')*x for x in [A,B,C]]

def pos(L,Z,top=8):
    co = [F(0)]*(top+1)
    for k in range(2,top+1):
        n=3*k+1
        vl,vh=sq(n)
        av=mom(3*k+1,1)/mom(3*k,0)
        assert 2*vl*(vl-av) > F('.489')
        assert (4*n+1)*av-4*vl**3 < -F('.023')
        U=min(1,(1+F('.065')*sq(pl)[0]/2)*expminus(F('.065')*vh*sq(1-L)[1]))
        den=1+F(3,4)*vh*Z
        p=F(3,4)*Z/den
        w=mom(3*k,0)*U*sum(L**j for j in range(k-1))*Z**(k-2)/((3*den)**k*fac(k))
        co[k-2]+=w
        co[k-1]+=F('.24')*w*k*p/vh
        co[k]+=F('.24')*w*k*(k+1)*p**2
    return co

def bern(i,D,p,q,d):
    return sum(comb(p,j)*d**(p-j)*comb(D-p-q,i-q-j)
               for j in range(p+1) if i>=q+j)/comb(D,i)
def verify(Z,abc,co,saving=F('.56')):
    A,B,C=abc
    d=1+F('1.98')*Z
    D=len(co)+3
    def coeff(i):
        return (sum(x*bern(i,D,4,j,d) for j,x in enumerate(co))
                +(A-saving)*bern(i,D,2,0,d)+B*Z*bern(i,D,1,1,d)
                +C*Z**2*bern(i,D,0,2,d))
    return min(coeff(i) for i in range(D+1))
def lowerfmt(x):
    return '%d/100000000' % (x*10**8//1)

def up(a):
    t = 0
    u = 100000
    while u-t>1:
        m=(t+u)//2
        if F(m,10000)**2 < a:
            t=m
        else:
            u=m
    return F(u,10000)

def posrow(L,Z,top=10):
    def momlow(j):
        return F(1,2) if j==0 else F('.39894') if j==1 else (j-1)*momlow(j-2)
    co=[F(0)]*(top+1)
    for k in range(2,top+1):
        v=up(3*k+1)
        U=min(1,(1+F('.065')*F('1.7724')/2)*expminus(F('.065')*v*up(1-L),3))
        den=1+F(3,4)*v*Z
        p=F(3,4)*Z/den
        w=momlow(3*k)*U*sum(L**j for j in range(k-1))*Z**(k-2)/((3*den)**k*fac(k))
        co[k-2]+=w
        co[k-1]+=F('.24')*w*k*p/v
        co[k]+=F('.24')*w*k*(k+1)*p**2
    return [F(x*10000//1,10000) for x in co]
def posmin(Z,co):
    return min(sum(x*bern(i,len(co)+1,2,j,1+F('1.98')*Z) for j,x in enumerate(co))
               for i in range(len(co)+2))

def negtail(p,x):
    t=F(x)
    Q=(F(1,2)-imom(0,t,1),F(1,2)-imom(0,t,0))
    A=F('.942')*(imom(6,t,0)/18+p*t*t*Q[0])
    bl,bh=(t**5/18-p*t+2*p*Q[i]/(norm[1-i]*expminus(t*t/2,50-i)) for i in (0,1))
    return A,bl,bh

def highmoments(top):
    assert F('.39894')<norm[0] and F('1.7724')<sq(pl)[0]
    for k in range(2,top+1):
        n=3*k+1
        v=sq(n)[0]
        av=mom(3*k+1,1)/mom(3*k,0)
        assert 2*v*(v-av)>F('.489')
        assert (4*n+1)*av-4*v**3<min(-F('.021'),-F('.023') if k<=8 else F(0))
def universal():
    highmoments(10)
    for p,xs,b_values,a_bounds in [
      (1,['1.60','1.65','1.70'],['-.02938','-.00305','.03652'],['.15148','.16242']),
      (2,['2.16','2.18','2.20'],['-.11782','-.04587','.03084'],['.30093','.25259'])]:
        assert negtail(p,'1')[0]>F(a_bounds[0])
        assert negtail(p,xs[1])[0]>F(a_bounds[1])
        for x,b in zip(xs,b_values):
            val,lo,hi=negtail(p,x)
            assert F(x)**4<18*p
            assert F(b)-F('.0001')<lo<=hi<F(b)+F('.0001')
        assert F(a_bounds[1])+(F(b_values[1])-F('.0001'))*(F(xs[2])-F(xs[1]))/4>F('.050')+F('.101')*p
    for l,h,z,a in [(0,250,500,1908),(250,500,708,1793),(500,650,807,2015),
                    (650,750,867,2237),(750,850,922,2419),(850,925,962,2705),(925,1000,1000,2973)]:
        L,H,Z=(F(v,1000) for v in [l,h,z])
        assert Z*Z>=H
        C=posrow(L,Z)
        p=posmin(Z,C)
        assert p>=F(a,10000)
        g=p+F('.050')+F('.101')/max(H,F('.5'))
        assert g>F('.4068')
        print(l,h,z,lowerfmt(p),lowerfmt(g))
    print('R147 passes')
if __name__ == '__main__':
    universal()
