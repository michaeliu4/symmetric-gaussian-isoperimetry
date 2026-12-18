"""Independent symbolic verification of every tail interpolation degree."""
import ast,pathlib
import sympy as s
root=pathlib.Path(__file__).resolve().parent
z,p,C=s.symbols('z p C')
for ch in 'bcdefghijkl':
 source=ast.parse((root/f'S98zzz{ch}.py').read_text())
 fn=next(v for v in source.body if isinstance(v,ast.FunctionDef) and v.name=='value')
 code=compile(ast.Module(body=[fn],type_ignores=[]),'tail_value','exec')
 for b in ([0,1] if ch in 'jkl' else [1]):
  ns={'f':lambda x:s.Rational(str(x)),'Q':s.Rational,'C':C,'b':s.Rational(b)}
  exec(code,ns)
  val=s.cancel(ns['value'](z,p))
  numerator,denominator=s.fraction(val)
  assert not denominator.has(z,p),(ch,'uncleared denominator',denominator)
  poly=s.Poly(numerator,z,p)
  degrees=poly.degree(z),poly.degree(p)
  cap=(14,9) if ch in 'bc' else (14,10)
  assert all(a<=b for a,b in zip(degrees,cap)),(ch,degrees)
  print(ch,b,degrees,'polynomial confirmed',flush=True)
