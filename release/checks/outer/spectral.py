"""Independent direct Sturm tests for the angular covariance prices.
Construct the rational expression of V067 at g, rather than replaying
the published coefficient matrices. Check over the complete intervals.
"""
from aperture import positive,Poly,rat
from knots import A,knot
from joins import one,out8,data,digits
z=Poly([0,1])
def q(s):return rat(digits(s))
def test(n,b0,b1,h,price,zeta,uc,R,dmin,bounds,coeff,mult,log=False,hinge=False):
    a,u,v,w,x,b=map(q,bounds)
    mid=2/b0+b1
    g=lambda y:3*y+1/y-mid
    dmax=(price-2)/b0
    assert 0<a<=u<v<w<x<=b and 3*a*a<1<3*b*b
    assert g(a)>dmax and g(b)>dmax and g(u)>=dmin>=g(v) and g(w)<=dmin<=g(x)
    assert R>0 and R*R>=n-1+b1*R and 0<dmin*R<=1 and uc>0
    A0,B,C,ga,gb,delta=coeff
    assert mult>0 and 0<b0<b1<1 and delta>=0 and C<=0
    J=n-1+(R+b1)**2
    assert C+mult*b1*(J/(4*n) if log else R**2/(2*n))>=0
    if log:assert h>=b1
    if hinge:
        assert 3*h>=R and price<=3
        m=(n+2)*b0/price*(1-(price-2-b0/R)/2)
        raw=(m-q('.31'))*10;aa=q(int(raw.p//raw.q))/10
        assert h<aa<m<=R
        d=n-1;L=d-(z-b1)*(R+b1)
        target=4*z*(m-z)**2*(L**2+q('2/3')*d*(m-z)**2)-q('.0026')*J*d*(aa-z)*(R-z)**2*(z+R)**2
        positive(target,h,aa)
    # At g=z/(1+z^2-b1*z) and D=e/z, multiply the price
    # minus the squared norm by z (1+z^2-b1*z)^2.
    den=1+z*z-b1*z
    for l,r,e in [(a,b,z*dmax),(u,x,z*dmin),(a,v,3*z*z+1-mid*z),(w,b,3*z*z+1-mid*z)]:
        rhs=(A0*z+C*(e-q('.4')*z))*den**2 + B*z*den*(n*z-uc*den)
        rhs+=(ga*z+gb*e)*(n*z**2-den)*den+delta*(e*den-n*z**4)*den
        lhs=mult*n*z*(z*(1-zeta*z)-(uc-zeta)/n*den)**2
        positive(rhs-lhs,l,r)
def n9():
    r=knot[8][2]
    for left,right,c in [('.35531','.37','2.170'),('.37','.37991','2.204')]:
        upper=A(right)+A(c)/A(left)
        assert upper<A('6.478')
    for z0 in ['.15','2.1']:
        assert 3*A(z0)+1/A(z0)>A('6.478')
    # Derivative in z has the sign of cz-eta, so only the two
    # endpoints need checking. Enclose b on 25 equal subintervals.
    for i in range(25):
        b=A(A('.3555')+i*A('.001'),A('.0005'))
        eta=(r-A('.75'))/(r*r-b*r+1);c=(A('.75')+eta)/r
        assert 2*c>b*eta and 2*eta>b*c
        for y in (A('.15'),A('2.1')):
            assert (c*y-eta)**2<A('.044')*(1-b*y+y*y)
def run():
    n9()
    means=['2.95 3.22 .31','3.14 3.38 .29','3.30 3.54 .28','3.45 3.68 .27','3.59 3.82 .26']
    narrow=[(10,r) for r in data(one(out8,'V078*independent.js'))]+data(one(out8,'S097*replay.py'))
    assert len(narrow)==12
    for n,row in narrow:
        a,h,b,om,(c,kn,cc)=row[0]
        ze=q('.72') if n==10 else q('.64') if n==11 or (n==12 and q(a)<q('.36')) else q('.495')
        test(n,q(a),q(b),q(h),q(c),ze,*map(q,means[n-10].split()),kn,list(map(q,cc)),q(1))
    print('V077 radius-sensitive price and all 12 smaller V067 prices PASS',flush=True)
    count=hinges=logs=0
    for fn in sorted(out8.glob('[GV]*chi8*replay.py')):
        for row in data(fn):
            n,a,b,h,et,c,ze,lam,angular,radial,limits=row
            assert n>=15 and q(lam)>1
            *cc,theta=[q(v)/10**14 for v in radial[-11:-4]]
            mult=q('.55163529')*(n+4)/(4*n)*theta*q(lam)*q(angular[-1])**2
            hinge=fn.name.startswith('G116')
            log=hinge or fn.name.startswith('G113B')
            test(n,q(a),q(b),q(h),q(c),q(ze),*map(q,limits[:3]),limits[3:],cc,mult,log,hinge)
            count+=1;hinges+=hinge;logs+=log
    assert (count,hinges,logs)==(201,43,46)
    print('201 remaining prices including 46 logarithmic bounds and 43 hinge tests PASS')
if __name__=='__main__':run()
