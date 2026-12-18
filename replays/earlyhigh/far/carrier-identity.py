import sympy as S
s,t,x,b=S.symbols('s t x b',positive=True)
p=1+s*s;D=1+s*x*t;R=b/p+2*x*s/p**2
ks=-s*t*t/D;kss=(s*s*t**4-t*t)/D**2;kt=-b-t*(p+s*x*t)/D
N=x*s**3/p*t*t+(1-2*x*x*s*s/p**2-b*x*s/p)*t-R
Q=N/D
LK=-x*x*(s*s/p*kss+2*s/p**2*ks)+(p/s+x*b*(s*s-1)/p)*ks+1+b*R
assert S.cancel(LK-S.diff(Q,t)-Q*kt)==0
assert S.cancel(N.subs(t,-1/(s*x))+1/(s*p*x))==0
phi=1/p;r0=-p**3+6*x*x*s*s*(1-s*s)-2*b*x*s*p*(s*s-1)+b*(b*p+2*x*s)*p
Lphi=-x*x*S.diff(s*s/p*S.diff(phi,s),s)+(p/s+x*b*(s*s-1)/p)*S.diff(phi,s)+(1+b*R)*phi
assert S.cancel(Lphi*p**4-r0)==0
print('Three exact nodal-ODE and carrier-correction identities passed')
