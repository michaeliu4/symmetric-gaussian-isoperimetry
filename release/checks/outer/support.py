"""Independent exact reconstruction of the eighth-phase signed short supports.
The polynomials come directly from the displayed scalar identity. The matrix
of each box gives tensor Bernstein coefficients via homogeneous substitution.
"""
from aperture import md,table,rat,Poly
from flint import fmpq as Q,fmpq_mat as Mat
from math import comb,prod
from functools import lru_cache
from fractions import Fraction
def q(x):return rat(Fraction(x))
@lru_cache(None)
def matrix(n,left,right):
    # Column i gives coefficients of (left+right*x)^i (1+x)^(n-i).
    columns=[(Poly([left,right])**i)*(Poly([1,1])**(n-i)) for i in range(n+1)]
    return Mat([[p[j]/Q(comb(n,j)) for p in columns] for j in range(n+1)]).numer_denom()
@lru_cache(None)
def patch(n,edges):
    pts=[q(x) for x in edges.split()]
    assert pts[0]==0 and pts[-1]==1
    return [(z.transpose(),d) for z,d in (matrix(n,l,h) for l,h in zip(pts,pts[1:]))]
def signed(R,A,H,b,sign,price,adverse,favorable):
    t=Poly([0,1]); s=R*t
    a=s*(1+sum(v*t**(2*j) for j,v in enumerate(A,1)))
    da=a.derivative()/R
    h=sum(v*(t**(2*j+1)-t**13) for j,v in enumerate(H,1))
    dh=h.derivative()/R;d2h=dh.derivative()/R
    assert R*R/Q(23)<Q(3,8)
    M=sum(s**(2*j)*Q(1 if j<10 or sign<0 else 8,1 if j<10 or sign<0 else 5)/prod(range(1,2*j+2,2)) for j in range(11))
    # Coefficients in ascending powers of |z|.
    q0,q2=(adverse,-adverse) if sign<0 else (favorable,0)
    P=[1+s*a-da,sign*(-b*a-price*s*M+d2h-s*dh+q0*h),da+b*dh,sign*(-d2h+q2*h)]
    for tri,deg in [(0,9),(1,24)]:
        M=Mat(15,deg+1)
        for j,p in enumerate(P):
            for i,c in enumerate(p):
                if not c:continue
                assert (i+j)%2==0 and i+j>=2
                M[(i+j)//2-1,j if tri==0 else i]=c
        yield M
def run():
    boxes=[matrix(14,Q(i,20),Q(i+1,20)) for i in range(20)]
    ab=md('129-129B').split('### R129b.')
    for group,body,bmin,adverse,fav in [('122',md('121'),'.288',2304,0),('129a',ab[0],'.315',820,0),
        ('129b',ab[1],'.307',1080,0),('129c',md('129C'),'.297',1560,0),('129d',md('129D'),'.320',1080,q('.17'))]:
        edges='0 .4 .6 .75 .85 .92 .96 .982 1' if group=='129d' else '0 .5 .78 .90 .96 1'
        rows=table(body,17);m=Q(1);count=0
        for line in rows:
            b1,R,*v=map(q,line);A=[x/10**10 for x in v[:10]];H=[x/10**10 for x in v[10:]]
            v=Mat(15,1);s=Q(0)
            for j,h in enumerate(H):
                s+=h;v[j,0]=s
            v=v.numer_denom()[0]
            assert all(min((B*v).entries())>0 for B,_ in boxes)
            for b in [q(bmin),b1]:
                for eps,p in [(-1,q('.95723')),(1,q('.96920'))]:
                    for d,Z in zip([9,24],signed(R,A,H,b,eps,p,adverse,fav)):
                        Z,div=Z.numer_denom()
                        for B,bden in boxes:
                            top=B*Z
                            for W,wden in patch(d,edges):
                                coeff=(top*W).entries()
                                z=Q(min(coeff),div*bden*wden)
                                assert z>0,(group,b1,R,eps,b,z)
                                m=min(m,z);count+=len(coeff)
        assert rows
        print(group,len(rows),'rows',count,'exact tensor coefficients, lower bound',m.p*10**7//m.q,'/10^7',flush=True)
if __name__=='__main__':run()
