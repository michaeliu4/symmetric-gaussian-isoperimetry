# R175 adapted from G181, exact rational signs. Python 3 with sympy.
from sympy import symbols, Poly, Rational as Q
from math import comb
s=symbols('s')
q=s*s
rows=[(380,360,70),(400,330,70),(450,310,65),(500,100,30),(740,0,0)]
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
 (105,40,1690,950,3880),
 (120,40,1610,770,3800),
 (125,45,1700,840,3320),
 (135,45,1660,740,3020),
 (147,50,1685,718,2880),
 (172,55,1660,526,1910)
]
HH=(s-1)**2*(1+s)
for phi,h,k,a,f in trials:
    w=k*q+a*(q-1)+f*HH

    for pp in (w,):
        p=Poly(pp,s)
        test(p,Q(0),Q(1));test(p,Q(1),Q(4));test(p,Q(4),None)
    for i,(x,u,t) in enumerate(rows):
        psi=12+phi
        L1=rows[i+1][0] if i<4 else 1000
        
        for d in [max(0,x-250), max(224 if x==0 else 0,L1-220)]:
            C=135 if x<500 else 190
            for ii in range(2):
                if ii:
                    D=20000*s**9
                    N=psi*D+u*(20000*q*q+200*t*q*(q-1)+t*t*(q-1)**2)
                    cuts=[Q(1),Q(2),Q(5,2)] 
                else:
                    D=(1+q)**2*(3+q);N=psi*D+16*u
                    cuts=[Q(0),Q(1)]
                # J=180(1+s)[7+2.2(s-4)_+ -(.0625/4)/(.00288*(1+s))]
                J=1260*(1+s)-Q(15625,16)
                for tail in ([0] if not ii else [20*(s-1)**4,110*s]):
                    L=J*(C*d**2+10**6*tail)-45000*q*d**2*(1+s)
                    for p in [Poly(L,s),Poly(N*L-h*h*J*(10**6*D-N*w),s)]:
                        for l,r in zip(cuts,cuts[1:]):test(p,l,r)
    print(phi,h,*stat,flush=True)


# Also G196a: X+Y>=1 or 4XY>=(1-X-Y)^2.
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
    psi=12
    d=max(0,x-250)
    C=135 if x<500 else 190
    for ii in (0,1):
        if ii:
            D=20000*s**9
            N=(psi+(34 if x==500 else 0))*D+u*(20000*q*q+200*t*q*(q-1)+t*t*(q-1)**2)
            l,r=Q(1),Q(5,2)
        else:
            D=(1+q)**2*(3+q);N=psi*D+16*u
            l,r=Q(0),Q(1)
        X=N*(2*q+7*HH)
        Y=Q(118,5)*(C*d**2+10**6*(20*(s-1)**4 if ii else 0))
        p=10**9*X+1000*D*(Y-10**9)
        either(Poly(p,s),Poly(4*10**9*X*Y*1000*D-p*p,s),l,r)
print('G196a',stat)
stat=[0,0,0]
for phi,h,k,a,f in trials:
    assert (k*Q(25,4)+a*Q(21,4)+f*Q(63,8))*(phi+12)>=10**6
for C in (135,190):
    for d in (0,780):
        for ii in (1,2):
            J=(1260+(396*(s-4) if ii==2 else 0))*(1+s)-Q(15625,16)
            for tail in (20*(s-1)**4,110*s):
                L=J*(C*d**2+10**6*tail)-45000*q*d**2*(1+s)
                cuts=[Q(5,2),Q(4)] if ii==1 else [Q(4),Q(6),None]
                for l,r in zip(cuts,cuts[1:]):test(Poly(L,s),l,r)
print(stat)
