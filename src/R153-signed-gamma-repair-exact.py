"""R153 signed gamma and corrected S98h angular arithmetic. Python 3.9+, sympy."""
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
                       for k in range(100+i))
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
def better(L,Z,top=10):
    co=posrow(L,Z,top)
    for k in range(2,top+1):
        v=up(3*k+3)
        U=min(1,(1+F('.065')*F('1.7724')/2)*expminus(F('.065')*v*up(1-L),3))
        den=1+F(3,4)*v*Z
        den1=1+F(7,12)*v*Z
        w=mom(3*k+2,0)*U*sum(L**j for j in range(k-1))*Z**k/((3*den)**k*fac(k))
        co[k]+=F(3*k,80)*w/(den*den1)
    return [F(x*100000//1,100000) for x in co]
def improve(H,Z):
    A,B,C=neg(H,Z)
    al,ah=(v/3 for v in sq(H/2))
    t=min(1/Z,sq(F(2,3)/ah)[0])
    B+=F('.942')*imom(7,t,0)/36
    C+=F('.942')*((F(25,16)-F(11,12))*imom(8,t,0)-F(3,4)*ah*imom(10,t,1))/18
    return A,B,C
def negpoly(H,Z,mid=F('.53'),nn=9):
    al,ah=(v/3 for v in sq(H/2))
    assert mid**2>=F(3,2)*ah
    co=[F(0)]*(13+2*nn)
    def add(k,e,c):
        for j in range(nn+1+(c<0)):
            co[k+2*j+1-e]+=norm[c<0]*c*F((-1)**j,(k+2*j+1)*2**j*fac(j))
    add(6,0,F(1,18))
    co[2]+=1/(2*H)
    add(0,-2,-1/H)
    add(7,1,F('.942')/12)
    add(9,1,-ah*F('.942')/18)
    add(8,2,F('.942')*F(25,16*18))
    add(10,2,-F('.942')*F(9,4*18)*ah)
    add(12,2,F('.942')*F(7,12*18)*al**2)
    n=len(co)-1
    def B(i):
        return sum(x*sum(F(comb(i,j)*comb(n-i,k-j),comb(n,k))/mid**j/Z**(k-j) for j in range(k+1)) for k,x in enumerate(co) if x)
    return min(map(B,range(n+1)))

def central():
    V=F('1.55')
    T=F('1.26')
    assert F('.942')*sq(F('.375'))[0]*V>sq(ph)[1]/2
    assert norm[1]*expminus(T*T/2,12)<F('.182')
    assert F('.058')*(F('.4')*V**7/(18*56)+T**2*F('.182')*(V-T)**2/V)<F('.0015')
    for l,h,z,small,large1,large2 in [(0,250,500,5349,0,0),(250,500,708,5364,1915,3598),
                      (400,500,708,5632,2165,3598),(500,550,742,5740,2303,3285),
                      (550,600,775,5762,2358,3008),(600,625,791,5848,2454,2882)]:
        L,H,Z=(F(v,1000) for v in[l,h,z])
        assert Z**2>=H
        H=max(H,F('.5'))
        mid=min(Z,F('.53'))
        val=verify(mid,improve(H,mid),better(L,mid),F(0))
        assert val>F(small,10000)
        if Z>mid:
            p=posmin(Z,better(L,Z))
            a=negpoly(H,Z)
            assert a>F(large2,10000) and p>=F(large1,10000)
            print(l,h,'rational lower bounds:',lowerfmt(val),lowerfmt(p),lowerfmt(a))
        else:
            print(l,h,'small z only:',lowerfmt(val))
    print('R148 passes')

def gain(H,Z,part):
    al,ah=(v/3 for v in sq(H/2))
    lo = sq(1/al)[1]
    hi = min(1/Z,sq(2/al)[0])
    assert lo<hi, (H,Z,float(lo),float(hi))
    def dd(j,i):
        return imom(j,hi,i)-imom(j,lo,1-i)
    return F('1.884')/H*([al*dd(4,0)-dd(2,1), dd(3,0)-al*dd(5,1)][part])
def improve1(H,Z):
    A,B,C=improve(H,Z)
    return (A+gain(H,Z,0),B+gain(H,Z,1),C)

def local(H,L,Z,lo,goal):
    A,B,C=improve(H,Z)
    co=better(L,Z)
    d=1+F('1.98')*Z
    D=len(co)+3
    t0=lo*d/(Z*(1+F('1.98')*lo))
    def coeff(i):
        return (sum(x*bern(i,D,4,j,d) for j,x in enumerate(co))
                +(A-goal)*bern(i,D,2,0,d)+B*Z*bern(i,D,1,1,d)
                +C*Z**2*bern(i,D,0,2,d))
    C0=[coeff(i) for i in range(D+1)]
    return min(sum(C0[i+j]*comb(D-i,j)*t0**j*(1-t0)**(D-i-j) for j in range(D-i+1)) for i in range(D+1))
for l,h,z,goal in [[0,250,500,53],[250,500,530,53],[400,500,530,55],[500,550,530,55],[550,600,530,53],[600,625,530,53]]:
    L,H,Z=F(l,1000),max(F(h,1000),F('.5')),F(z,1000)
    xs=[F(i,1000) for i in (0,470,z) if i<=z]
    signs=[local(H,L,b,a,F(goal,100)) for a,b in zip(xs,xs[1:])]
    assert min(signs)>F('.00068')
    print('R148 fix',l,h,z,[lowerfmt(xx) for xx in signs])
highmoments(10)
for l,h,z in [[0,250,160],[250,400,200],[400,500,224],[500,575,240],[575,675,260],[675,750,274],[750,850,292],[850,925,305],[925,1000,317]]:
    L,H,Z=F(l,1000),max(F(h,1000),F('.5')),F(z,1000)
    assert Z**2>=F(h,10000)
    a=verify(Z,improve1(H,Z),better(L,Z),F('.64'))
    assert a>F('.0047')
    print('R153',l,h,z,lowerfmt(a))


# Exact S98h anisotropic pressure certificate; deterministic polynomial
# operations only (Python 3+sympy). Decimal printouts informational only.
# S98g (g.5) fixed coefficient signs and the auxiliary degree-seven sign.
# Standard Python; no optimization, interval grid, quadrature, or floating point.
from fractions import Fraction as F
from math import comb
def add(*args):
    out={}
    for P in args:
        for k,v in P.items(): out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def scale(P,c): return {k:v*c for k,v in P.items()}
def mul(P,Q):
    return add(*[{(i+r,j+s):a*b for (i,j),a in P.items()} for (r,s),b in Q.items()])
def coeff(P,i,j): return P.get((i,j),0)
X={(0,0):1,(8,1):1,(0,1):-1}
U={(0,0):1,(1,1):-4,(0,1):4}
V={(2,0):1,(1,0):-2,(0,0):1}
W={(10,1):-1,(1,1):10,(0,1):-9}
c=F(1,2)
for b2 in [90]:
    for tail in [0,1]:
      g={(0,0):20+4-b2,(1,0):-4+2*b2,(2,0):-b2} if not tail else {(0,0):F(96,5)-F(b2,25)}
      for a,A in enumerate([{(0,0):2},{(0,0):F(7,2),(0,1):-3}]):
        P=add(mul(A,U),mul(add(mul(X,g),{(0,0):1,(0,1):-1}),V),W)
        D=add(mul(X,mul(P,P)),scale(mul(A,A),-1))
        n=max(i for i,j in D)-2
        L={(i,j):sum((i+1-k)*coeff(D,k,j) for k in range(i+1)) for i in range(n+1) for j in range(6)}
        assert mul(L,V)==D
        rows=[]
        for m in range(6):
            v=[sum(L[i,j]*c**j*comb(5-j,m) for j in range(6)) for i in range(n+1)]
            t0=F(6,5) if tail else 1
            u=[sum(v[i]*comb(i,k)*t0**(i-k) for i in range(k,n+1)) for k in range(n+1)]
            if not tail:u=[sum(u[i]*F(1,5)**i*comb(n-i,k-i) for i in range(k+1)) for k in range(n+1)]
            rows.extend(u)
        assert min(rows)>=0
        print(b2,'tail',tail,'A',a,'min',min(rows), 'where', divmod(rows.index(min(rows)),n+1))

from sympy import symbols, Rational as F, Poly, expand
from math import comb
r,t,w,z=symbols('r t w z')
def comb0(n,i):
    if i<0 or i>n:return 0
    return comb(n,i)
def univar(P,lo,hi,show=True):
    v=Poly(P,r);L=v.degree()
    tab=[sum(a*comb(j,k)*lo**(j-k)*((hi-lo)**k) for (j,),a in v.terms() if j>=k) for k in range(L+1)]
    tab=[sum(tab[k]*comb(L-k,j-k) for k in range(j+1)) for j in range(L+1)]
    if show:print('poly',L,'min',float(min(tab)))
    assert min(tab)>0
    return min(tab)
m=F('.317'); B=F('.065');c=F('.30')
# N terms after multiplication by r^7; MB=x^4*NB
def coefs(R2,Rhi,Rlo=r):
    p=2*R2-1
    return [F('.49825')*Rlo*R2**2-F('.2505')*R2**2,(F('.988')-F('.669')*Rhi)*p*R2/4,(F('.32')-F('.08425')*R2)*p**2/4]
A0,B0,D0=coefs(r*r,r)
f=2*r*(r+1)-F('.63');p=2*r*r-1
def premise():
    lo=F('.707');hi=F(5,3)
    for P in [F('.30')*r**3-F('.49835')*r+F('.2505'), F('.09')**2*16*r**10-(F('.988')-F('.669')*r)**2*p**3,F('.060')*r**7-D0]:
        print([float(univar(P,l,h,False)) for l,h in [(lo,F('.90')),(F('.90'),1),(1,F('1.1')),(F('1.1'),F('1.30')),(F('1.30'),hi)]])
    U=4*f*A0*(f*D0+c*(1-p)*r**7)-(F('1.031')*r**7-f*B0)**2*p
    print(univar(U,lo,1));print(univar(f*D0+(c*(1-p)-F('.106'))*r**7,lo,1))
    return U
def poly3(big=False,tail=False):
    x=1+t; R2=(1+x**8)/2; L=1+2*t+5*t*t+4*t**3-3*t**4; Hi=L+14*t**6
    g=F('1.8')+4*t+90*t*t
    Na,Nb,Nd=coefs(R2,Hi,L)
    if big:h=m*w*z;b=B*w
    else:h=m*w;b=B*w*z
    ZZ=m*h if tail else h*h
    NN=Na*b*b+Nb*x**4*b*h+Nd*ZZ
    J=c*ZZ*(x**8-1)+b*x**4*(h+c*ZZ*h+8*c*(m+h)*(ZZ-h*h))
    if not tail:NN=NN/w**2;J=J/w**2
    for front in [True,False]:
        C=4-F('.30')*(1-30*t)**2 if front else 4
        P=Poly(C*NN+L*R2**3*g*2*R2*t*t-Hi*R2**3*x*x*J,t,w,z)
        yield P
def triples(P,lo,hi,extra_t=0,extra_w=0,extra_z=0):
    d,e,f=P.degree_list();D=d+extra_t;E=e+extra_w;F=f+extra_z
    M=[[0]*(f+1) for _ in range(e+1)]
    table={}; terms=P.terms()
    # powers in shifted radial
    for (i,j,k),a in terms:
        for p in range(i+1):table[p,j,k]=table.get((p,j,k),0)+a*comb(i,p)*(lo**(i-p))*((hi-lo)**p)
    bad={}; strict=[]
    assert max(extra_t,extra_w,extra_z)==0
    for p in range(D+1):
        mat=[[sum(comb0(D-l,p-l)*table.get((l,j,k),0) for l in range(min(p,d)+1)) for k in range(f+1)] for j in range(e+1)]
        for v in range(E+1):
            row=[sum(comb0(E-j,v-j)*mat[j][k] for j in range(min(v,e)+1)) for k in range(f+1)]
            for m in range(F+1):
                a=sum(comb0(F-k,m-k)*row[k] for k in range(min(m,f)+1))
                assert a>=0 and (a>0 or v<E)
                if a==0:bad[p,v,m]=a
                else: strict.append(a)
    assert min(strict)*500>1
    return len(bad),float(min(strict))
def suite():
    for a in [0,1]:
      for b in [0,1]:
       for i,P in enumerate(poly3(a,b)):
        lo,hi=[(0,F(1,30)),(F(1,30),F(1,5))][i]
        for z0,z1 in ([(0,F(1,2)),(F(1,2),1)] if (a,b,i)==(1,0,0) else [(0,1)]):
            Q=Poly(P.as_expr().subs(z,z0+(z1-z0)*z),t,w,z); print(a,b,i,Q.degree_list(),triples(Q,lo,hi),flush=True)
premise();suite()
