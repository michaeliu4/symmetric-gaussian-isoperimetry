# G155 exact scalar checks. Each sign is a bivariate Bernstein expansion.
from sympy import QQ
from sympy.polys.rings import ring
from math import lcm, comb
from functools import cache
import numpy as np
R,y,z=ring('y,z',QQ)
def q(a):return QQ(int(round(a*10**8)),10**8)
u={"L":[[[-1657000,-1657000,-1605762,-1504170,-1349698,-1179346,-938476,-762589,-524790,-332199,-138136,43931],[0,0,243,3440,-4982,31152,-16921,39889,6136,17028,16270,15236]],[[-1657000,-1657000,-1605716,-1502853,-1352115,-1164414,-928889,-725001,-500575,-298446,-104100,77552],[0,0,277,611,8612,5714,23048,15550,21572,20898,19912,18640]]],"R":[[[351448,4356922,8826665,13467871,17902543,22039731,26151086,29040557,31941336],[121888,99140,37260,-67255,-113574,-52916,-453857,-32417,-23618]],[[620416,4616760,8998604,13495064,17653086,22340090,25147193,29289882,32032033],[149120,121136,54723,-79618,120700,-499360,579369,-299040,-113378]]]}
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
    A,h=mat(n,*map(q,I));B,g=mat(d,*map(q,J))
    return (A[:,it]@(M@B.T)).min()/(k*h*g)
@cache
def scalar(b,x,mode):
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
    for w,(a,d) in zip([(q(.5)-x)/q(.12),(x-q(.38))/q(.12)],rows):
        for i in range(n+1):
            Y+=w*(a[i]+10*b*d[i])*comb(n,i)*(s**i*(1-s)**(n-i) if left else (s-1)**i*2**(n-i))
    Y=Y/(1000000 if left else 8000000)
    CD=(s*s if left else R.one)*((s*s-1)*(q(-.0139) if left else q(.00012)-q(.0917)*b)-q(.00584)*b*x*s)
    J=q(.226)*x*(q(.345)-q(.36)*(x-q(.38)))
    B=-q(.0065)*(1+s)*((s-1)**2+(0 if left else q(.05)*(s-1))+q(.000625))-q(.10)*(x-b)**2-(0 if left else q(.02)*(s-1)**4)
    Z=(s*s-1)*(f*f-(q(.48889) if left else e)**2)+(-q(.002156)*(1-s) if left else q(.488)*(q(.20)*b-q(.01))*(f-e))+2*(f-q(.516)*(s*z+q(.01)))**2
    K=q(2.4)*s**3*(q(.93)-z)*(b*(z*x-q(.10))+q(.005))
    base=Y+M*(B+Z-K-b*s**3*(s if left else 1)*J-r*CD-delta*(1-r)*q(.5289)*s*s)
    return den*(T*T*base-M*delta*r*P)-M*delta*hh**2,(R.zero if left else y**10*M*den)
gates=[(.38,.40,.83,.884,.21,.40,.49),(.40,.425,.81,.869,.24,.38,.46),(.425,.45,.81,.850,.24,.35,.43),(.45,.50,.79,.831,.29,.32,.39)]
for x0,x1,z0,z1,*mu in gates:
    out=[]
    for mode,i,I in [(0,0,(0,1)),(1,0,(1,1.00075)),(2,0,(1.00074,1.0071)),(2,0,(1.007,1.027)),(2,1,(1.007,1.0113)),(2,2,(1.0112,1.017)),(2,3,(1.0169,1.027))]:
        J=(z0,z1) if i else (.1,z0 if I[0]==1.007 else z1)
        results=[]
        for b in map(q,[.065,.10]):
            for x in map(q,[x0,x1]):
                A,B=scalar(b,x,mode)
                if i:A=A*(q(1.32)-z**2)+q(mu[i-1])*B*((x*z-q(.10))**2-((x-q(x0))*z)**2)
                results.append(bound(A,12 if not mode else 290,6 if i else 4,I,J))
        out.append(min(results))
    print(x0,*out,flush=True)
