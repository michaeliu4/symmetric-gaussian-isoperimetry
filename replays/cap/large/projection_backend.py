from fractions import Fraction
from functools import lru_cache
from flint import fmpq,fmpz
@lru_cache(None)
def Q(a=0,b=None):
    if b is not None:return fmpq(a,b)
    if isinstance(a,fmpq):return a
    if isinstance(a,(int,fmpz)):return fmpq(a)
    if isinstance(a,str):
        v=Fraction(a);return fmpq(v.numerator,v.denominator)
    raise TypeError(('Non-exact rational input',type(a),a))
def divide(a,b):
    if not isinstance(a,(int,fmpz,fmpq)) or not isinstance(b,(int,fmpz,fmpq)):raise TypeError(('Non-exact division',type(a),type(b)))
    return fmpq(a)/fmpq(b)
