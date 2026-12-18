# G181, exact rational signs. Python 3 with sympy.
from sympy import symbols, Poly, Rational as Q
from math import comb
s=symbols('s')
q=s*s
rows=[(0,600,65),(240,500,65),(300,400,65),(350,300,70),(380,360,70),(400,330,70),(450,310,65),(500,100,30),(707,0,0)]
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
        L1=rows[i+1][0] if i<8 else 1000
        if L1==707:L1=708
        for d in [max(0,x-200), max(200 if x==0 else 0,L1-147)]:
            C=135 if x<500 else 190
            for ii in range(3):
                if ii:
                    D=20000*s**9
                    N=(12+phi)*D+u*(20000*q*q+200*t*q*(q-1)+t*t*(q-1)**2)
                    cuts=[Q(1),Q(2),Q(4)] if ii==1 else [Q(4),Q(6),None]
                else:
                    D=(1+q)**2*(3+q);N=(12+phi)*D+16*u
                    cuts=[Q(0),Q(1)]
                # J=180(1+s)[7+2.2(s-4)_+ -(.04/4)/(.00288*(1+s))]
                J=(1260+(396*(s-4) if ii==2 else 0))*(1+s)-625
                for tail in ([0] if not ii else [20*(s-1)**4,110*s]):
                    L=J*(C*d**2+10**6*tail)-45000*q*d**2*(1+s)
                    for p in [Poly(L,s),Poly(N*L-h*h*J*(10**6*D-N*w),s)]:
                        for l,r in zip(cuts,cuts[1:]):test(p,l,r)
    print(phi,h,*stat,flush=True)
