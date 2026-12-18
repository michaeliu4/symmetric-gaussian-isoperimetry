"""Exact interval audit of the vanishing R107 prices in V070 and V072."""
from fractions import Fraction as F
class I:
    def __init__(self,a,b=None):self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
    def __add__(self,x):
        x=iv(x);return I(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,x):return self+-iv(x)
    def __rsub__(self,x):return iv(x)+-self
    def __mul__(self,x):
        x=iv(x);y=[self.a*x.a,self.a*x.b,self.b*x.a,self.b*x.b];return I(min(y),max(y))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=iv(x);assert x.a*x.b>0;return self*I(1/x.b,1/x.a)
    def __rtruediv__(self,x):return iv(x)/self
def iv(x):return x if isinstance(x,I) else I(x)
for n,R0,eps,ze,bl,bh,zl,zh,cap,rows in [
    (6,'2.47197185377463640493643421284834430838698477372','1e-47','.69','.4492','.502','.18','1.852','.057',[(None,'.46','1.99'),('.46','.47','1.91'),('.47','.48','1.91'),('.48','.49','1.90'),('.49','.496','1.89'),('.496','.502','1.89')]),
    (7,'2.6632324746840749427116409423039301655560370342176264','1e-52','.70','.4103','.45','.163','2.045','.053',[('.4103','.42','2.08'),('.42','.43','2'),('.43','.44','2'),('.44','.45','1.96')])]:
    R0,eps,ze,bl,bh,zl,zh,cap=map(F,(R0,eps,ze,bl,bh,zl,zh,cap));R=I(R0,R0+eps);b=I(bl,bh);d=n-1
    ceiling=F(0)
    for lo,hi,h in rows:
        lo=F(lo) if lo else R0-F(d)/R0;hi,h=map(F,(hi,h))
        C=3-(h-hi)**2/d;assert hi**2<C
        top=lo+C/lo;ceiling=max(ceiling,top)
        assert top<3*zl+1/zl and top<3*zh+1/zh
    eta=lambda bb:(R-ze)/(R*R-bb*R+1)
    ee=eta(b);cc=(ze+ee)/R
    assert (2*ee-b*cc).a>0 and (2*cc-b*ee).a>0
    bounds=[]
    for z,bb,sign in [(zl,bh,-1),(zh,bl,1)]:
        # The sign persists throughout b, fixing which pressure endpoint maximizes the square.
        allsign=ze*z/R+ee*(z/R-1)
        assert allsign.b<0 if sign<0 else allsign.a>0
        e=eta(bb);c=(ze+e)/R;v=c*z-e
        square=max(v.a*v.a,v.b*v.b)
        upper=square/(1-bh*z+z*z)
        assert upper<cap
        bounds.append(upper)
    print(n,'spectral ceiling',float(ceiling),'endpoint price uppers',*[float(x) for x in bounds],'strict cap',float(cap))
print('Both vanishing covariance prices certified with the true-radius enclosures.')
