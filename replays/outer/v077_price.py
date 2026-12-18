"""Independent rational interval check of V077's B=.044 angular price."""
from fractions import Fraction as F
def iv(x):return (F(x),F(x))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    v=[x*y for x in a for y in b];return min(v),max(v)
def div(a,b):
    assert b[0]>0
    return mul(a,(1/b[1],1/b[0]))
R0=F('3.011659596728689179279355859120997148643030481633119034475603')
R=(R0,R0+F('1e-60'));ze=iv('.75');bs=(F('.35531'),F('.38'))
eta=div(sub(R,ze),add(sub(mul(R,R),mul(bs,R)),iv(1)))
c=div(add(ze,eta),R)
assert sub(mul(iv(2),c),mul(bs,eta))[0]>0
assert sub(mul(iv(2),eta),mul(bs,c))[0]>0
assert sub(mul(c,iv('.15')),eta)[1]<0
assert sub(mul(c,iv('2.1')),eta)[0]>0
assert F('.37')+F('2.170')/F('.35531689')<F('6.478')
assert F('.37991')+F('2.204')/F('.37')<F('6.478')
for z,b,bound in [('.15','.38','.042856'),('2.1','.35531','.043305')]:
    z,b=iv(z),iv(b)
    et=div(sub(R,ze),add(sub(mul(R,R),mul(b,R)),iv(1)))
    ce=div(add(ze,et),R);v=sub(mul(ce,z),et)
    den=add(sub(iv(1),mul(iv('.38'),z)),mul(z,z))
    ratio=div(mul(v,v),den)
    assert ratio[1]<F(bound)<F('.044')
    print('endpoint',str(z[0]),'ratio upper',float(ratio[1]))
print('V077 B=.044 price, monotonicity signs and z brackets passed')
