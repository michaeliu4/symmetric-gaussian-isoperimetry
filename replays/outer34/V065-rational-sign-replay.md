# V65 reproducibility appendix

Optional exact verification of the seven polynomial coefficient floors and AM-GM bound. Run standard Python 3 with SymPy; no optimization flags.

```python
if not __debug__:raise RuntimeError("Use Python without -O")
from fractions import Fraction as F
import sympy as sp
import math
rows=[[0.5015,0.515,7.9,1.875,0.1081,0.06634,0.05524,0.06416],[0.515,0.523,7.75,1.83,0.1108,0.06759,0.05575,0.06413],[0.523,0.54,7.65,1.82,0.1137,0.06821,0.05699,0.06354],[0.54,0.557,7.45,1.81,0.1179,0.06994,0.05794,0.06753],[0.557,0.577,7.2,1.81,0.1227,0.07218,0.06117,0.06805]]
s=sp.Symbol('s')
def pp(l,r,L,h,gamma,a,c,d,b):
 y=s*s;M=1+y/10;N=1+F(22,100)*y;O=1+2*y
 D=M**3*N**2*O**2
 Q=M**3*N*O*(a*N*O+c*O+d*N)
 R=M**3*(a*N**2*O**2+c*(1-F(22,100)*y)*O**2+d*(1-2*y)*N**2)
 f=F(112,1000)*s*M**2*N**2*O**2
 fp=F(112,1000)*(1-y/10)*M*N**2*O**2
 fpp=-F(224,10000)*s*(3-y/10)*N**2*O**2
 Q=Q+F(3,10**8)*D*y**3;R=R+F(21,10**8)*D*y**3
 A=(b*10/23-F(7,10000)-F(7,10)*gamma)*D+Q*y-R;B=-s*D-b*s*Q-s*fp+fpp;C=2*b*10/23*D+R+b*fp;E=-fpp
 z=(h-F(12,100))/(L-F(12,100));w=L-F(12,100)
 t=((h-b)**2-(r-l)**2/4)/4;v=(h-b)*w/2
 A+=t*gamma*D;B+=t*f
 J=A+z*B+z*z*C+z**3*E
 Y=B+2*z*C+3*z*z*E+(gamma*D+z*f)*v
 X=C+3*z*E+(gamma*D+z*f)*(w*w/4)+f*v
 W=E+f*w*w/4
 A,B,C,E,J,Y,X,W=[sp.Poly(a,s) for a in (A,B,C,E,J,Y,X,W)]
 return (A,B,C,E,z),(J,Y,X,W)
def signs(P,l,r=None):
 N=P.degree()
 if r is None:T=P.shift(l).compose(sp.Poly(4*s,s))
 else:
  X=sp.Poly(1+s,s)
  Y=sp.Poly(l+r*s,s)
  T=sp.Poly(0,s)
  for i,c in enumerate(P.all_coeffs()):
   T=T*Y+X**i*c
 return min(T.all_coeffs())
def ck(row,b):
 (A,B,C,E,z),(J,Y,X,W)=pp(*row,b)
 D=4*J*X**3-18*J*Y*X*W-Y**2*X**2+4*Y**3*W+27*J**2*W**2
 l=F(3,10);r=F(7,10)
 T=-(B+2*z*C+3*z*z*E)
 tests=[(4*A*C-B*B,0,l), (T,l,r), (T,r,F(93,10)), (J,0,r),(J,r,F(93,10)), (Y,0,r),(D,r)]
 return [signs(*w) for w in tests]
for row in rows:
 row=list(map(lambda x:F(str(x)),row))
 l,r,L,h,g,a,c,d=row
 X=F(23,10)*g
 for e in (l*F(106,230), r*(1+12/L**2)*F(10,23)):
  assert (X+e-F(7,10000))**2<4*X*e
 z=[min(k) for k in zip(*(ck(row,b) for b in row[:2]))]
 print([float(x) for x in z]); assert all(x>F(str(v)) for x,v in zip(z,[.0069,.027,2.86,.016,.016,.47,159]))

```

Rounded-down comparisons are done before conversion; displayed minima in the following trace are diagnostic only.

```
[0.00756013805315241, 0.09382069030370109, 3.0434751746210837, 0.017516022828990067, 0.017516022828990067, 0.6279650838848374, 173.32806860216968]
[0.006906750958419391, 0.09316660313816474, 3.0531924135854367, 0.020528022523830784, 0.020528022523830784, 0.4788817149172157, 255.65552480149853]
[0.009731421382354725, 0.080203439835694, 3.0166684257853444, 0.01834702045994206, 0.01834702045994206, 0.4780177766541739, 218.5464864481412]
[0.010680751304691724, 0.059074591474744795, 2.960322338075073, 0.025360153166869383, 0.025360153166869383, 0.4860424337326193, 311.41834716100993]
[0.007005122234269083, 0.02745402492247959, 2.864990460397663, 0.016676242619726243, 0.016676242619726243, 0.5418025642454243, 159.0374656470833]

```
