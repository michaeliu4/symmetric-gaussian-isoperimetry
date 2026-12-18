# R175 adapted from G181, exact rational signs. Python 3 with sympy.
from sympy import symbols, Poly, Rational as Q
from math import comb
s=symbols('s')
q=s*s
rows=[(0,600,65),(260,500,65),(300,400,65),(350,300,70),(380,360,70),(400,330,70),(450,310,65),(500,100,30),(680,0,0)]
stat=[0,0,0]
def test(p,l,r,depth=0):
    d=p.degree()
    if p.is_zero:return
    a=p.all_coeffs()[::-1]; c=[]
    for k in range(d+1):
        c.append(sum(a[i]*comb(i,k)*l**(i-k) for i in range(k,d+1)))
    if r is None:
        assert min(c)>=0, (p,c)
        stat[0]+=1;return
    b=[sum(c[k]*(r-l)**k*Q(comb(j,k),comb(d,k)) for k in range(j+1)) for j in range(d+1)]
    if min(b)<0:
        assert depth<10,(p,l,r)
        m=(l+r)/2;test(p,l,m,depth+1);test(p,m,r,depth+1)
    else:
        stat[1]=max(stat[1],depth);stat[2]+=1

out=Poly(14*q+21*(s-1)**2*(1+s)-10,s)
test(out,Q(0),Q(1));test(out,Q(1),None)
stat=[0,0,0]
trials=[
 (25,18,1594,742,6520),
 (25,22,1620,1062,8150),
 (40,22,1577,912,7300),
 (40,26,1639,1063,5700),
 (60,22,1522,733,6360),
 (60,26,1573,942,5100),
 (60,30,1624,865,5110),
 (60,35,1662,803,5670),
 (80,26,1505,837,5800),
 (80,30,1563,760,4530),
 (80,35,1604,698,4560),
 (100,30,1506,667,4040),
 (100,35,1548,606,4050),
 (100,40,1574,566,4050)
]
HH=(s-1)**2*(1+s)
for phi,h,k,a,f in trials:
    w=k*q+a*(q-1)+f*HH
    r=w*(10000*k-10000*a*(q-1)+3*k*k*HH)-10000*k*k*q
    for pp in (w,r):
        p=Poly(pp,s)
        test(p,Q(0),Q(1));test(p,Q(1),Q(4));test(p,Q(4),None)
    for i,(x,u,t) in enumerate(rows):
        psi=12+phi+(20 if x==260 else 33 if x==300 else 34 if x==350 else 0)
        L1=rows[i+1][0] if i<8 else 1000
        
        for d in [max(0,x-Q(223607,1000)), max(224 if x==0 else 0,L1-200)]:
            C=135 if x<500 else 190
            for ii in range(2):
                if ii:
                    D=20000*s**9
                    N=psi*D+u*(20000*q*q+200*t*q*(q-1)+t*t*(q-1)**2)
                    cuts=[Q(1),Q(2),Q(5,2)] 
                else:
                    D=(1+q)**2*(3+q);N=psi*D+16*u
                    cuts=[Q(0),Q(1)]
                # J=180(1+s)[7+2.2(s-4)_+ -(.050/4)/(.00288*(1+s))]
                J=1260*(1+s)-Q(3125,4)
                for tail in ([0] if not ii else [20*(s-1)**4,110*s]):
                    L=J*(C*d**2+10**6*tail)-45000*q*d**2*(1+s)
                    for p in [Poly(L,s),Poly(N*L-h*h*J*(10**6*D-N*w),s)]:
                        for l,r in zip(cuts,cuts[1:]):test(p,l,r)
    print(phi,h,*stat,flush=True)


# Also G175: X+Y>=1 or 4XY>=(1-X-Y)^2.
def bern(p,l,r):
    d=p.degree(); a=p.all_coeffs()[::-1]
    c=[sum(a[i]*comb(i,j)*l**(i-j) for i in range(j,d+1)) for j in range(d+1)]
    return [sum(c[k]*(r-l)**k*Q(comb(j,k),comb(d,k)) for k in range(j+1)) for j in range(d+1)]
def either(p0,p1,l,r,depth=0):
    if min(bern(p0,l,r))>=0 or min(bern(p1,l,r))>=0:
        stat[1]=max(stat[1],depth);stat[2]+=1;return
    assert depth<11,(i,ii,l,r)
    m=(l+r)/2
    either(p0,p1,l,m,depth+1);either(p0,p1,m,r,depth+1)
stat=[0,0,0]
for i,(x,u,t) in enumerate(rows):
    psi=12+(20 if x==260 else 33 if x==300 else 34 if x==350 else 0)
    d=max(0,x-Q(223607,1000))
    C=135 if x<500 else 190
    for ii in (0,1):
        if ii:
            D=20000*s**9
            N=psi*D+u*(20000*q*q+200*t*q*(q-1)+t*t*(q-1)**2)
            l,r=Q(1),Q(5,2)
        else:
            D=(1+q)**2*(3+q);N=psi*D+16*u
            l,r=Q(0),Q(1)
        X=N*(2*q+7*HH)
        Y=22*(C*d**2+10**6*(20*(s-1)**4 if ii else 0))
        p=10**9*X+1000*D*(Y-10**9)
        either(Poly(p,s),Poly(4*10**9*X*Y*1000*D-p*p,s),l,r)
print('G175',stat)
stat=[0,0,0]
for phi,h,k,a,f in trials:
    assert (k*Q(25,4)+a*Q(21,4)+f*Q(63,8))*(phi+12)>=10**6
for C in (135,190):
    for d in (0,800):
        for ii in (1,2):
            J=(1260+(396*(s-4) if ii==2 else 0))*(1+s)-Q(3125,4)
            for tail in (20*(s-1)**4,110*s):
                L=J*(C*d**2+10**6*tail)-45000*q*d**2*(1+s)
                cuts=[Q(5,2),Q(4)] if ii==1 else [Q(4),Q(6),None]
                for l,r in zip(cuts,cuts[1:]):test(Poly(L,s),l,r)
print(stat)
