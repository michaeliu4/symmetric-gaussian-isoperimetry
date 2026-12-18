"""Exact GMP-backed rationals, decimal parsed by Python Fraction. No floats in signs."""
from flint import fmpq
from fractions import Fraction
from functools import cache
@cache
def Rational(n=0,d=None):
    if d is not None:return fmpq(n,d)
    if isinstance(n,str):
        a=Fraction(n)
        return fmpq(a.numerator,a.denominator)
    return fmpq(n)
