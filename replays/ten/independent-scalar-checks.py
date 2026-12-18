from fractions import Fraction as F
from math import factorial, prod
import json
f=lambda s:F(str(s))
# B063: reduced scalar aperture in the difficult b < b10 sector.
eta=f('.48026629'); eps=f('.006051'); mv=f('.5649667141')
c=f('.625'); gap=eps/(8-eta/((1-mv)*c))
Plow=f('.55309889')-eta*gap
blow=f('.33492597')-eta*gap/((1-mv)*c)
assert gap<f('.000971') and Plow>f('.55263') and blow>f('.33320')
assert f('.55263')/mv>f('.978')
assert f('.55309891')/f('.5649667138')<f('.9791')
# R141: endpoint convexity reductions (expanded sum has positive R^2,R^3,R^4,
# and positive S and 1/S contributions; second derivatives are nonnegative).
def D_over_S(R,S):
 return f('.006051')-f('.265')*f('.45')*R+(-f('.05')+f('.726')*R)*S+f('.088')*R**4*(f('.341')+4*S/(f('.989')*R))**2/S
endpoints=[D_over_S(f(r),f(s)) for r,s in [('.034','.108'),('.06','.108'),('.06','.01')]]
assert all(x<0 for x in endpoints)
main=f('.341')*f('.06')*f('.00047')
shift=f('.006')*f('.968')*(f('.006051')-f('.265')*f('.06')/f('1.06')+f('.066')*f('.01')+f('.006')*(f('.95')*f('1.03')-f('.1')))
err=f('.176')*f('.06')**4*(f('.341')+4*f('.01')/(f('.989')*f('.06')))**2+f('16.8')*f('.06')**2*f('.006')**2
assert main+shift+err<0
# R143: Fourier remainder at the farthest half-radius cell.
remainder=f('19.3')**10*prod(range(1,38,2))/F(384*factorial(38)*2**38)
assert remainder<f('0.00000000000000000000000107')
# Rank ten cone two-mode initialization: alpha=-s(s+d-2), Laguerre factor d+2s.
d=9;s=F(-4,3)
assert -s*(s+d-2)==F(68,9)<8
assert s-1==F(-7,3) and s+1==F(-1,3)
assert d+2*s==F(19,3) and d+2*s-2==F(13,3)>0
print(json.dumps({'B063_gap_upper':float(gap),'B063_P_lower':float(Plow),'B063_b_lower':float(blow),'R141_D0_over_S_endpoints':list(map(float,endpoints)),'R141_shifted_D_upper':float(main+shift+err),'R143_jet_remainder':float(remainder),'rank_ten_cone_modes':'both negative; cutoff exponent 13/3'},indent=2))
# R141 supporting quadratic and moment limits; use rational upper bounds only.
ylo=f('3.064'); rlo=f('3.17213'); rhi=f('3.17214')
assert 1+9/rlo**2<f('1.8946')
assert 18/rlo**3-f('.33492597')*(1+9/rhi**2)<0
assert 54/ylo**4+(1+9/ylo**2)*(1+9/ylo**2+f('.335')**2)<f('4.7')
assert f('.9473')+f('2.35')*f('.108')**2/12<f('.95')
assert f('1.1')**2>f('.341')**2*f('10.1')
assert (150-11*f('10.1'))**2>f('.341')**2*f('10.1')*150
assert f('5.197')**2>27 and f('12.248')**2>150
assert 18+f('.341')**2/8*(f('5.197')+2)**2+f('.124')*f('12.248')*f('5.197')<27
assert 10*f('.35')**2/8<F(1,6)
print('Additional R140/R141 analytic scalar inequalities: PASS')
# R143 displayed coefficient-sum bounds, read exact data without importing verifier.
import ast
from pathlib import Path
module=ast.parse(Path('R143-rank-ten-knot-directed-replay.py').read_text())
row=next(ast.literal_eval(n.value) for n in module.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='row' for t in n.targets))
a=[F(x,10**12) for x in row[1]]; cdata=[F(x,10**17) for x in row[2]]
S=f('2.9'); E=f('1.18'); diff=F(18)
def polyp(cs):return sum(abs(x)*S**i for i,x in enumerate(cs))
def polyd(cs):return sum(i*abs(x)*S**(i-1) for i,x in enumerate(cs) if i)
def tapered(cs,k):return E**k*polyp(cs),E**k*polyd(cs)+k*E**(k-1)*polyp(cs)/4
base=[(polyp([0]+a[:9]),polyd([0]+a[:9])),(polyp([0]+a[9:16])+f('.00002'),polyd([0]+a[9:16])),tapered(a[16:23],5)]
tilt=[tapered(a[23:29],3),tapered(a[29:35],4),tapered(a[35:41],6)]
vals=[B[0]+diff*T[0] for B,T in zip(base,tilt)]
rder=[B[1]+T[0]+diff*T[1] for B,T in zip(base,tilt)]
uder=[T[0] for T in tilt]
assert all(x<f(y) for x,y in zip(vals,[1200,8,5])),vals
assert all(x<f(y) for x,y in zip(rder,[2700,14,12])),rder
assert all(x<f(y) for x,y in zip(uder,[32,'.34','.20'])),uder
radial=[[polyp(cs),polyd(cs)] for cs in [cdata[:16],cdata[16:32],cdata[32:43],cdata[43:55]]]
assert all(x<500000 for pair in radial for x in pair),radial
print(json.dumps({'R143_field_bounds':list(map(float,vals)),'R143_r_derivative_bounds':list(map(float,rder)),'R143_u_derivative_bounds':list(map(float,uder)),'R143_radial_max_bound':float(max(x for pair in radial for x in pair))},indent=2))
