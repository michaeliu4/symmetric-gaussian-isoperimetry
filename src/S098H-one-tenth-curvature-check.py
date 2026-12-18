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
def coefs(R2,Rhi):
    p=2*R2-1
    return [F('.6986')*R2**3-F('.2515')*R2**2,(F('.988')-F('.669')*Rhi)*p*R2/4,(F('.2825')-F('.084')*R2)*p**2/4]
A0,B0,D0=coefs(r*r,r)
f=2*r*(r+1)-F('.63');p=2*r*r-1
def premise():
    lo=F('.707');hi=F(5,3)
    for P in [F('.45')*r**3-F('.6987')*r*r+F('.2515'), F('.09')**2*16*r**10-(F('.988')-F('.669')*r)**2*p**3,F('.05')*r**7-D0]:
        print([float(univar(P,l,h,False)) for l,h in [(lo,F('.90')),(F('.90'),1),(1,F('1.1')),(F('1.1'),F('1.45')),(F('1.45'),hi)]])
    U=4*f*A0*(f*D0+c*(1-p)*r**7)-(F('1.243')*r**7-f*B0)**2*p
    print(univar(U,lo,1))
    return U
def poly3(big=False,tail=False):
    x=1+t; R2=(1+x**8)/2; L=1+2*t+5*t*t+4*t**3-3*t**4; Hi=L+14*t**6
    g=F('1.8')+4*t+90*t*t
    Na,Nb,Nd=coefs(R2,Hi)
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
    return len(bad),float(min(strict))
def suite():
    for a in [0,1]:
      for b in [0,1]:
       for i,P in enumerate(poly3(a,b)):
        lo,hi=[(0,F(1,30)),(F(1,30),F(1,5))][i]
        print(a,b,i,P.degree_list(),triples(P,lo,hi),flush=True)
premise();suite()