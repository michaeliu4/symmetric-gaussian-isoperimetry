"""16/17 contact. Propagate four simultaneous upper bounds, using rational arithmetic.
Run with python3. Checks the numerical implications in the trial section. See also gap.py.
"""
from fractions import Fraction as Q
from math import isqrt

def require(p):
    if not p:
        raise ArithmeticError('failed rational comparison')

b, a0, T, B, sigma, w = map(Q, ('.25342','.25083','1.017','2.08','.4','.73'))
yl, ymin, Dm = map(Q, ('.55','.965','.097'))
prec = 10**10
def up(x, scale=prec):
    return Q(-(-x*scale//1),scale)
def sqrtlo(x):
    return Q(isqrt((x*prec**2)//1),prec)
def root(x):
    return sqrtlo(x)+Q(1,prec)

def rank(d):
    return up((root(1+108*(1+d)/a0**2)-1)/54)

require(1/(1-b*b/4)<T and 1/(1-Q('.356')*(1-a0/w))<Q('1.306'))
require(w*T*B < 9*a0 and 1/T/B < yl)
require(47*Q('.14')**2<Q('.935') and 1-b*b>Q('.935'))
require(Q('.14')/b>yl and rank(Q('.381'))<Q('.89'))
require(Q('.330')+Q('.78')*b*b<Q('.381') and Q('.325')+Q('.805')*b*b<Q('.381'))
require(Q('.315')+b*b<Q('.381') and 2+b*b*(Q('.89')+Q('.381')*Q('.792'))<B)
require(Q('.90')*Q('.88')==Q('.792'))
require(Q('.88')<(1-w*b-2*b*b*(Q('.89')-1/(T*B)))*Q('1.16'))
def exterior(l):
    H=l+root(l*Q('.88')/Q('.935'))
    return (Q('.130')/Q('.935')*Q('.88')+Q('.254')*(Q('.178')*l+Q('.196')*H))/Q('.134')
require(b*exterior(Q('.792'))<Q('.457'))
require(Q('.457')/a0<Q('1.823') and rank(Dm)<ymin-Q('1.823')*Dm)

def maxquad(p,c,l):
    # max over 0 <= x <= l of p x + c sqrt(x/2)
    if p>=0 or c*c >= 8*p*p*l:
        return p*l+c*root(l/2)
    return -c*c/(8*p)

def step(d,G,k,l):
    Y = rank(d)
    require(yl<Y<Q('.89') and Dm<d and G>0)
    g = Q('.50')
    while 1-g*(2+b*b*(1+Y+d*l))+3*g*g*b*b<=0:
        g -= Q('.001')
    require(Q('.48')<=g<yl and Y-g<Q('.5'))
    e=b*b*k
    c=d*e
    ga=g-(2*Y-g)*e
    r=g-Y*e
    delta=G-ga
    require(r>0 and 0<=c<1 and delta>0 and Y>g*(1+Dm))
    low=ga+r*r*Dm/(Y-g*(1+Dm))
    require(0<low<G)
    Dnext=min(d,delta*(Y-g)/(r*r+g*delta))
    om=up((root(r*r+g*delta)-r)/g)
    require(2*om*r+g*om**2>=delta)
    K=Q('1.306')
    for _ in range(2):
        def ok(h):
            return h>b*Y*om and (h+a0*(yl-g))*(h-b*Y*om)**2 > b*K*(Y-g)*om**2
        # h<=.59 from a>.14, U<=.73. Otherwise use the translated square.
        i,j=0,590000
        while j-i>1:
            v=(i+j)//2
            if ok(Q(v,10**6)): j=v
            else: i=v
        h=Q(j,10**6)
        require(h==Q('.59') or ok(h))
        rho=min(w,b*Y+h)
        K=min(K,up((1+rho*max(0,rho-a0))/(1-c)))
    J=root(T*K)
    m=up(J*max(b*(Y-g),h)+B*c/a0)
    drift=(J-1)*rho/2
    Lm=g*a0-drift
    zeta=2*b*b*(Y-1/(T*B))
    # Affine bound N <= A0 + A1 gamma. Choose either valid line.
    A1=b*(rho+g*b)
    A0=g*g*b*b+e*m*m-ga*A1
    if A0+A1*G>w*b*G:
        A0,A1=Q(0),w*b
    V=A0+A1*G
    require(V>0 and B>2*A1 and B*G>2*V)
    dd=K*K*T*T*rho*root(T*c)/2
    psi=(1-b*b*l/2)/8-K*T/16*(2*b*root(l/2)+root(rho*b*G))**2
    coef=(1-b*b/4)**2-b*b*sigma/32*(2*(1+b*b/4)*(1+dd)+b/2)**2
    require(coef>0)
    Gn,kn,ln=G,k,l
    s=h/5
    fp=max((b*Y+2*s)**2/4+2*s*b*Y,h*(b*Y+h)-2*s*(h+2*b*Y))
    for u in (Q('.78'),Q('.86'),Q('.97')):
        m1=max(m*m/(8*s)-Lm/2,Q(0))
        if 2*u*u*b*l*m1*d>u*(2-u):
            continue
        P=u*u*b*m1*d*(B*G-2*V)-u*zeta-yl*a0*a0/2
        C=u*u*(root(V)*(J*fp+K*c)+2*s*(rho+drift+b*Y)*e*root(d)*root(K+B*B*k*d))
        slope=u*(2-u)*A1+(1-u)**2+u*zeta+u*u*b*s
        A=u*(2-u)*A0+u*u*b*s*k
        t=root(G/2)
        p2=max((P+C/(2*f(G)))**2 for f in (root,sqrtlo))
        Gn=min(Gn,t+A+slope*G+P*G/2+C*root(G)/2+p2*G*t/4)
        ln=min(ln,A+slope*G+(1+b*b/8)/4+maxquad(P,C,l))
        r0=1-sigma/2-2*slope
        p=P-a0*a0/8
        require(r0>=0)
        kn=min(kn,(Q('.5')+2*A-r0*low-sigma*psi+2*maxquad(p,C,l))/(sigma*coef),
               (Q('.5')+2*A-sigma*psi+2*maxquad(p-r0/2,C,l))/(sigma*(coef+r0)))
    return tuple(up(x,10**6) for x in (Dnext,Gn,kn,ln))

if __name__=='__main__':
    caps=tuple(map(Q,('.381','1.16','2.9','.792')))
    print('step        D      gamma      kappa     lambda')
    for i in range(61):
        print(f'{i:4}',*(f'{float(v):10.6f}' for v in caps))
        if caps[0]<=Q('.116') and caps[3]<=Q('.316'):
            break
        caps=step(*caps)
    d,G,k,l=caps
    require(d<=Q('.116') and l<=Q('.316'))
    cost=exterior(l)
    require(exterior(Q('.316'))<Q('1.34') and ymin-Q('1.34')*Q('.116')>Q('.8')>rank(Q('.116')))
    require(cost<Q('1.34') and ymin-cost*d>rank(d))
    print('Incompatible final bounds on y (outward rounded):',float(-up(cost*d-ymin,10**6)),float(rank(d)))

