"""Check V244's two independent tangential directions by exact elimination."""
import sympy as S
R,D,v,t,k,p,g,s,w,psi,W=S.symbols('R D v t k p g s w psi W',real=True)
X=S.symbols('X',real=True)
# X^2=D for the parallel direction; use W times X as the parallel variable.
Y,Q=S.symbols('Y Q',real=True)
# Coefficients below are divided by D, eliminating any square root of D.
parallel=R/D*(Y-p*(W+g))**2+v*Y**2-2*k*t*Y+t*k*k
parallel+=R*(Q+W+g)**2+2*(psi-w*W)*(Q+W+g)+(v*D+s)*Q**2
sol=S.solve([S.diff(parallel,Y),S.diff(parallel,Q)],[Y,Q])
out=S.factor(parallel.subs(sol))
u=D*v+s;j=k*t-v*p*g; SS=R+D*v
aa=u-(w+u)**2/(R+u)+p*p*v*R/SS
cc=2*u*g+2*(psi-u*g)*(w+u)/(R+u)-2*p*j*R/SS
ee=u*g*g-(psi-u*g)**2/(R+u)+t*(k-p*g)**2-(t-v)*(p*g)**2-D*j*j/SS
expected=aa*W**2+cc*W+ee
assert S.cancel(out-expected)==0
# The perpendicular component has u=s and no constant or mixed X term.
perp=R/D*(Y-p*W)**2+v*Y**2+R*(Q+W)**2-2*w*W*(Q+W)+s*Q**2
sol=S.solve([S.diff(perp,Y),S.diff(perp,Q)],[Y,Q])
assert S.cancel(perp.subs(sol)-(s-(w+s)**2/(R+s)+p*p*v*R/SS)*W**2)==0
print('V244 parallel and perpendicular square elimination PASS')
