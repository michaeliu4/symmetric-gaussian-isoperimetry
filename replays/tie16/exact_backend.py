"""Exact replay backend: decimal parsing via Fraction; arithmetic via fmpq."""
from fractions import Fraction
from functools import lru_cache
from flint import fmpq
@lru_cache(None)
def Q(a=0,b=None):
    if b is not None:
        return fmpq(a,b)
    if isinstance(a,fmpq): return a
    if isinstance(a,int): return fmpq(int(a))
    v=Fraction(str(a))
    return fmpq(v.numerator,v.denominator)
R=Q
def divide(a,b):
    if not isinstance(a,(int,fmpq)) or not isinstance(b,(int,fmpq)):
        raise TypeError(('Nonrational division',type(a),type(b),a,b))
    return fmpq(a)/fmpq(b)
