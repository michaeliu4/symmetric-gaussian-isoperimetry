"""Independent exact rational check of the eight radius margins in the local comparison."""
from fractions import Fraction as F
from math import isqrt, prod


def require(statement):
    if not statement:
        raise ValueError("Strict comparison failed")


def arctan_inverse(m):
    partial = sum(F((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(30))
    return partial, partial + F(1, 61*m**61)


a, b = arctan_inverse(5)
c, d = arctan_inverse(239)
pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
c_lo, c_hi = F('.79788456080286535587989211986876'), F('.79788456080286535587989211986877')
require(c_lo**2*pi_hi < 2 < c_hi**2*pi_lo)


def bounds(k, r, density=False):
    """Degree 79 and 80, termwise integration when checking the mass."""
    divisor = prod(range(k-2, 0, -2))
    norm_lo, norm_hi = (c_lo, c_hi) if k % 2 else (1, 1)
    term = r**(k-int(density))/divisor
    partial = term if density else term/k
    for j in range(1, 81):
        term *= -r*r/(2*j)
        if j == 80:
            lower = partial * norm_lo
        partial += term if density else term/(k+2*j)
    upper = partial*norm_hi
    require(0 < lower < upper)
    return lower, upper


print('r y z 10^4*gap rounded down to thousandths upper bound F_r(sqrt(r-1)) in millionths')
for k, target in enumerate([65,36,22,15,10,8,6,5], 2):
    y = F(isqrt((k+1)*10**14)-1, 10**7)
    require(y*y < k+1)
    ml, mu = bounds(k, y)
    require(F(1, 2) < ml < mu < 1)
    left, right = F(1, 2), F(5)
    for _ in range(28):
        midpoint = (left+right)/2
        if bounds(k-1, midpoint)[1] < ml:
            left = midpoint
        else:
            right = midpoint
    require(left*left > k-2 and bounds(k-1,left)[1] < ml)
    gap = 10**4*(bounds(k,y,True)[0] - bounds(k-1,left,True)[1])
    require(gap > target)
    top = F(isqrt((k-1)*10**14)+1, 10**7)
    require(top*top > k-1)
    median_test = bounds(k, top)[1]
    require(median_test < F(1,2))
    print(k, y, left, int(gap*1000)/1000, int(median_test*10**6)+1)
print('PASS')
