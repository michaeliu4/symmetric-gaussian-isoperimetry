# G156 exact scalar checks. Each sign is a bivariate Bernstein expansion.
from sympy import QQ
from sympy.polys.rings import ring
from math import lcm, comb
from functools import cache
import numpy as np
R,y,z=ring('y,z',QQ)
def q(a):return QQ(int(round(a*10**8)),10**8)
u={"L":[[[-1657000,-1657000,-1605686,-1503256,-1353955,-1171553,-962761,-759338,-546506,-347585,-154503,27704],[0,0,228,1420,3189,7780,9919,12020,13613,13679,13381,12636]],[[-1657000,-1657000,-1605654,-1503467,-1352307,-1170044,-951463,-746645,-532633,-329530,-136676,45725],[0,0,217,1973,2400,13541,6677,19965,14559,16404,15900,14920]]],"R":[[[221632,4230186,8743121,13458632,17980308,22058178,26055709,29017716,31949840],[101088,84698,36687,-39705,-89077,98016,-365036,120600,29800]],[[365800,4378622,8854617,13489075,17973957,22086631,25949904,29022312,31945752],[119360,97800,39010,-49119,-135788,-40878,-266809,82286,36088]]]}
@cache
def mat(n,l,r):
    m=lcm(int(l.denominator),int(r.denominator))
    L=int(l*m);H=int(r*m)
    v=[comb(n,i) for i in range(n+1)]
    h=lcm(*v)
    B=np.empty((n+1,n+1),dtype=object)
    for i in range(n+1):
        for j in range(n+1):B[j,i]=v[j]*(h//comb(n,j))*m**(n-i)
        w=[]
        for j in range(n+1):w.append(v[j]*L+(v[j-1]*H-w[-1] if j else 0))
        v=w
    return B,h*m**n
def bound(p,n,d,I,J):
    k=lcm(*(int(u.denominator) for u in p.values()))
    it=sorted(set(i for i,j in p)); ids={v:i for i,v in enumerate(it)}
    M=np.zeros((len(it),d+1),dtype=object)
    for (i,j),v in p.items():M[ids[i],j]=int(v*k)
    A,h=mat(n,*map(q,I))
    vals=A[:,it]@M
    pts=[J[0]]+[t for t in [.83,.855,.88,.905,.92] if J[0]<t<J[1]]+[J[1]]
    def lower(l,r):
        B,g=mat(d,q(l),q(r))
        return (vals@B.T).min()/(k*h*g)
    return min(map(lower,pts[:-1],pts[1:]))
@cache
def scalar(b,x,mode,high):
    left=mode==0
    s=y if left else y**20
    den=1-b*x*s
    h=q(.905); e=q(.49); c=q(.22); l=q(1.0015)
    # r=1-j, z>=.1
    r=((z-q(.10))/q(.83))**2
    if left:
        H=q(1.28)-q(.14)*s-q(.235)*s*s
        P=s*s*(q(.083)+q(.043)*s+q(.054975)*s*s)
        T=R.one
        M=R.one
    else:
        # H scaled by y^15, P by y^30
        H=h*R.one
        P=(1-h*h)*y**34+q(1.06)*(q(.75)*h)**2/q(1.7)*(y**34-1)+q(.3314)/q(1.8)*(y**70-y**34)-q(.2765)/q(1.8)*y**34*((y**2 if mode==1 else l)**18-1)
        T=y**15
        M=(1+s)**8
    F=e+c*(s-1)+(q(.35)*(s-l**10) if mode==2 else 0)
    hh=r*H+(1-r)*(q(1.28)-q(.25)*s)*T
    f=r*F+(1-r)*(q(.27)+q(.67)*s)
    delta=s*s-1+b*x*s
    rows=u['L' if left else 'R']
    n=len(rows[0][0])-1
    Y=R.zero
    for w,(a,d) in zip([(q(.38)-x)/q(.08),(x-q(.30))/q(.08)],rows):
        for i in range(n+1):
            Y+=w*(a[i]+10*b*d[i])*comb(n,i)*(s**i*(1-s)**(n-i) if left else (s-1)**i*2**(n-i))
    Y=Y/(1000000 if left else 8000000)
    CD=(s*s if left else R.one)*((s*s-1)*(q(-.0139) if left else q(.00012)-q(.0917)*b)-q(.00584)*b*x*s)
    J=7*({q(.30):q(.66944),q(.325):q(.68754),q(.35):q(.70474),q(.38):q(.72432)}[x]-q(.47))**4
    B=-q(.0065)*(1+s)*((s-1)**2+(0 if left else q(.05)*(s-1))+q(.000625))-q(.10)*(x-b)**2-(0 if left else q(.02)*(s-1)**4)
    Z=(s*s-1)*(f*f-(q(.48889) if left else e)**2)+(-q(.002156)*(1-s) if left else q(.488)*(q(.20)*b-q(.01))*(f-e))+(0 if high else 2)*(f-q(.516)*(s*z+q(.01)))**2
    K=q(2.4)*s**3*(q(.93)-z)*(b*(z*x-q(.10))+q(.005))
    base=Y+M*(B+Z-K-b*s**3*(s if left else 1)*J-r*CD-delta*(1-r)*q(.5289)*s*s)
    return den*(T*T*base-M*delta*r*P)-M*delta*hh**2,(R.zero if left else y**10*M*den)

gates=[(.30,.35,[.14,.21,.26,.32,.34,.36,.36]),(.35,.38,[.17,.25,.30,.36,.39,.41,.41])]
sets=[(0,-2,(0,1)),(1,-2,(1,1.00075)),(2,-2,(1.00074,1.0039)),(2,-1,(1.0038,1.027)),(2,0,(1.0038,1.0092)),(2,1,(1.0091,1.0133)),(2,2,(1.0132,1.017)),(2,3,(1.0169,1.0188)),(2,4,(1.0187,1.0205)),(2,5,(1.0204,1.0222)),(2,6,(1.0221,1.027))]
for x0,x1,mu in gates:
  for high in ([False,True] if x0==.30 else [False]):
    out=[]
    for mode,i,I in sets:
        if high and i==-1:continue
        J=(.93,.93) if high else (.83,.93) if i>=0 else (.1,.83 if i==-1 else .93)
        results=[]
        for b in map(q,[.065,.10]):
            for x in map(q,[x0,.325 if high else x1]):
                A,B=scalar(b,x,mode,high)
                if i>=0:A=A*(q(1.32)-z**2)+q(mu[i])*B*((x*z-q(.10))**2-((x-q(x0))*z)**2)
                results.append(bound(A,12 if not mode else 290,6 if i>=0 else 4,I,J))
        out.append(min(results))
    print(x0,high,*out,flush=True)
