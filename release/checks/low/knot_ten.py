"""Independent R143 exact coefficient check. Needs python-flint 0.9.0.

Run without -O. The input is *only* the two integer arrays in the archived
replay. Formulae are from R143 and V071. A degree-eight angular interpolant
is exact since every term has angular degree at most six. We verify the
zeroth and first powers at the singular endpoint *before* interval conversion.
"""
from pathlib import Path
import ast, sys
from fractions import Fraction
from math import comb,lcm,factorial
from functools import cache
from flint import fmpq as Q, fmpq_poly as Poly, fmpz_poly as Zpoly, fmpz_mat as Matrix
if not __debug__: raise RuntimeError("Assertions required")
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]
input_file=folder/'replays/ten/R143-rank-ten-knot-directed-replay.py'
raw,=[ast.literal_eval(n.value) for n in ast.parse(input_file.read_text()).body
      if isinstance(n,ast.Assign) and getattr(n.targets[0],'id',None)=='row']
a=[Q(i,10**12) for i in raw[1]]
c=[Q(i,10**17) for i in raw[2]]
assert len(a)==43 and len(c)==58 and c[32:43]==[0,0,Q(3,10000)]+8*[0]
def q(s):
    f=Fraction(s)
    return Q(f.numerator,f.denominator)
R=q('3.172133329552519447744005107223852035369477214469347502255162')
mid=q('.5649667139089184201019305535519995376231925073347194081405560589841954')
h=q('2.27')
x=Poly([0,1]); D=x+3; t=x*x; U=D**12; V=U*U
b0,b1=q('.3332'),q('.341')
beta=R-9/R; delta=(b1-b0)**2/4
alpha,lam,theta=a[41],a[42],c[57]
assert 0<alpha<q('.1') and 15<lam<16 and 0<theta<1
penalty=14*lam/(24*(lam-1))
price=Q(14,40)*lam*alpha**2*q('.553099')*q('.0378')
mu=q('.7')
SCALE=10**192
def rounded(z):
    z *= 10**75
    assert 2*(z.p%z.q)!=z.q
    return Q((2*z.p+z.q)//(2*z.q),10**75)
@cache
def seed(y):
    # Taylor recurrence evaluated as Horner polynomials on the rationals.
    n=139 if y<4 else 849
    a0,a1=Q(1),Q(1,10+2*n)
    for i in range(n,0,-1):
        r= -y*y/(2*i)
        a0,a1=1+r*a0,Q(1,8+2*i)+r*a1
    return rounded(a0/384), 0 if y==R else rounded(a1*y**10/384-mid)
p=seed(R)[0]*R**9
assert q('.55309889')<p<q('.553099')
@cache
def jet(y):
    g,w=seed(y)
    cs=[g,-y*g]
    for i in range(2,38): cs.append(-(y*cs[-1]+cs[-2])/i)
    j=Poly(cs)(x-y)
    if y==R:
        # Floor the monomial coefficients, restore the constant and slope at R.
        j=Poly([Q((z.p*10**100)//z.q,10**100) for z in j.coeffs()])
        j+=g-j(y)+(-y*g-j.derivative()(y))*(x-y)
    assert j(y)==g and j.derivative()(y)==-y*g
    F=j*x**9
    I=F.integral()
    return x*F,w+I-I(y)
def field(values,n,start=0,smoothing=0):
    # P(s)*(1-s/4)^smoothing, cleared by (x+3)^n, with s=4(x-R)/(x+3).
    s=Poly([0,1])
    z=Poly(values)*s**start*(1-s/4)**smoothing
    assert z.degree()<n
    f=sum(v*(4*(x-R))**i*D**(n-i) for i,v in enumerate(z.coeffs()))
    quotient,rem=divmod(f,D)
    assert not rem
    return f,f.derivative()-n*quotient
Y,Yr=field(c[:16],24)
N,Nr=field(c[16:32],24)
V0,Vr=field(c[32:43],24)
A,Ar=field(c[43:55],24)
fields=[(field(a[:9],12,1),field(a[23:29],12,smoothing=3)),
        (field(a[9:16],12,1),field(a[29:35],12,smoothing=4)),
        (field(a[16:23],12,smoothing=5),field(a[35:41],12,smoothing=6))]
@cache
def losses(b,k,el,i):
    u=x-i*(x-h); H=u-b; G=t-u*u
    def angular(f):
        ((l,dl),(v,dv))=f
        return l+(x-u)*v,dl+v+(x-u)*dv,-v
    phi,dr,du=angular(fields[0]); psi,pr,pu=angular(fields[1]); w,wr,wu=angular(fields[2])
    psi-=U*R**3*(b-beta)*a[16]/20
    def grad(r,s): return t*G*((r+x*k*H*s)**2+u*u*H*H*k*(1-k)*s*s)
    div=u*(phi+20*psi+x*w*(9*u-t*H))+G*(2*x*w+t*wr+x*t*k*H*wu)
    ang=grad(dr,du)/48+penalty*20*grad(pr-u*w,pu)/mu
    # M on the sum, with the tilt derivative in u written separately.
    def M(v,dv): return (t*(1-b*u)+(t-10)*u*u)*v-G*x*dv
    z=x-u
    tilt=M(Y,Yr)+z*M(N,Nr)+z*z*M(A,Ar)+(N+2*z*A)*G*(t*k*H-x)
    base=u*(tilt-t*V*((x-R)**2+z)/10**6)-t*theta*ang
    coeff=u*(t*V*(1-theta*price*(G+(u-R)**2))+t*V0*(el*u*(H*H-delta)-H)-x*Vr*k*H*G)
    d=beta+(b-beta)*Yr(R)/(R+3)**24/p
    return base,coeff,div,phi,u,d
def poly(y,b,k,el,i):
    L,W=jet(y)
    base,co,div,phi,u,d=losses(b,k,el,i)
    uf=u*(1-b*q('.76'))*(W-L/10+R*p/10)-q('.76')*(t*L-u*R*R*p)/10
    quadratic=div-alpha*U*uf
    mixed=u*u*(V*(-p+d*W-theta*W**2)+2*theta*U*phi*W)
    val=base+co*L+t*(mixed-theta*penalty*quadratic**2/(1-mu))
    assert val.degree()<=128
    if y==R and i==0: assert val(R)==0 and val.derivative()(R)==0
    return val

# Inverse of evaluation on nodes i=0,...,8 in Bernstein coordinates.
angular_matrix=Matrix([[comb(8,j)*i**j*(1-i)**(8-j) for j in range(9)] for i in range(9)])
rational=angular_matrix.inv().tolist()
den=lcm(*(int(z.q) for row in rational for z in row))
angular=Matrix([[int(den*z) for z in row] for row in rational])
assert den>0 and angular*angular_matrix==den*Matrix([[int(i==j) for i in range(9)] for j in range(9)])
negative=[sum(min(0,z) for z in row) for row in angular.tolist()]
def basis(l,r):
    # ith Bernstein coefficient of x^j on directed [l,r] equals the jth
    # symmetric mean of 128-i copies of l and i copies of r.
    d=lcm(int(l.q),int(r.q))
    L=Zpoly([d,int(d*l)]); R1=Zpoly([d,int(d*r)])
    denoms=[(d**128)*comb(128,j) for j in range(129)]
    tab=[]
    for i in range(129):
        h1=(L**(128-i)*R1**i).coeffs()
        tab.append([a*SCALE//b for a,b in zip(h1,denoms,strict=True)])
    return Matrix(tab).transpose()
def bisect(q,d=0):
    if min(q)>=0:return d
    assert d<10 and min(q[0],q[-1])>=0
    l,r=[q[0]],[q[-1]]
    while len(q)>1:
        q=[(x+y)//2 for x,y in zip(q,q[1:])]
        l.append(q[0]);r.append(q[-1])
    return max(bisect(l,d+1),bisect(r[::-1],d+1))
def certify(y,b,k,el,radial):
    # Floor each power coefficient. The entrywise error is <1.
    vals=[]
    for i in range(9):
        p=poly(y,b,k,el,i)
        v=(p.numer()*SCALE).coeffs()
        vals.append([a//p.denom() for a in v]+[0]*(129-len(v)))
    # A negative angular transform entry must pay one unit per input.
    cc=(angular*Matrix(vals)).tolist()
    for i,row in enumerate(cc):cc[i]=[a+negative[i] for a in row]
    # The radial matrix is nonnegative. A negative monomial coefficient
    # must use the ceil of the corresponding positive basis entry.
    err=[sum(min(0,z) for z in row) for row in cc]
    prod=(Matrix(cc)*radial).transpose().tolist()
    controls=[[u+v for u,v in zip(row,err)] for row in prod]
    if y==R: controls[0][0]=controls[1][0]=0
    return max(map(bisect,controls))
cells=[(h,q('2.6'),q('2.1')),(R,q('2.6'),R),(R,q('3.5'),R)]
cells.extend((Q(2*i-1,2),min(Q(2*i+1,2),q('19.3')),Q(i)) for i in range(4,20))
count=depth=0
for i,(l,r,y) in enumerate(cells):
    rad=basis(l,r)
    for b in [b0,b1]:
        for k,el in [(Q(0),Q(1,8)),(Q(1,36),Q(17,144)),(Q(1,12),Q(1,9)),(Q(1),Q(1,9))]:
            depth=max(depth,certify(y,b,k,el,rad))
            count+=129
    print('cell',i+1,'cumulative controls',count,'max depth',depth,flush=True)
assert count==19608
print('PASS: all 19 radial cells and 32 structural zeros checked')
