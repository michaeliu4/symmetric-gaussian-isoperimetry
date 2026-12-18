# G180, exact rational signs. Python 3 with sympy.
from sympy import symbols, Poly, Rational as Q
from math import comb
s=symbols('s')
q=s*s
w=1660*q+880*(q-1)+7600*(s-1)**2*(s+1)
# w=1000 times the base. J=1000*9(1+s)*(base+24q-.04q/(.00288(1+s))).
J=(1+s)*(w+24000*q)*9-125000*q
rows=[(0,600,65),(240,500,65),(300,400,65),(350,300,70),(380,360,70),(400,330,70),(450,310,65),(500,100,30),(707,0,0)]
stat=[0,0,0]
def test(p,l,r,depth=0):
    d=p.degree()
    if p.is_zero:return
    a=p.all_coeffs()[::-1]; c=[]
    for k in range(d+1):
        c.append(sum(a[i]*comb(i,k)*l**(i-k) for i in range(k,d+1)))
    if r is None:
        assert min(c)>=0
        stat[0]+=1;return
    b=[sum(c[k]*(r-l)**k*Q(comb(j,k),comb(d,k)) for k in range(j+1)) for j in range(d+1)]
    if min(b)<0:
        assert depth<10,(p,l,r)
        m=(l+r)/2;test(p,l,m,depth+1);test(p,m,r,depth+1)
    else:
        stat[1]=max(stat[1],depth);stat[2]+=1
test(Poly(w,s),Q(0),Q(1));test(Poly(w,s),Q(1),None)
for x,u,t in rows:
    for d in [max(0,x-200),900]:
        C=135 if x<500 else 190
        for isright,tail in [(False,0),(True,20*(s-1)**4),(True,110*s)]:
            if isright:
                D=20000*s**9
                N=12*D+u*(20000*q*q+200*t*q*(q-1)+t*t*(q-1)**2)
                cuts=[Q(1),Q(2),Q(4),Q(6),None]
            else:
                D=(1+q)**2*(3+q);N=12*D+16*u
                cuts=[Q(0),Q(1)]
            # N/D=1000(W+.012). L=10^9 J*(C d²+tail-q²d²/[J/(9000(1+s))]).
            L=J*(C*d**2+10**6*tail)-9*10**6*q*q*d**2*(1+s)
            for p in [Poly(L,s),Poly(N*L-256*J*(10**6*D-N*w),s)]:
                for l,r in zip(cuts,cuts[1:]):test(p,l,r)
    print(x, *stat)
