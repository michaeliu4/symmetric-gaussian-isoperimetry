"""Independent V283 coefficient expansion from §3, including closed edges."""
import sympy as s
from math import comb
from independent_exact import q
u,w=s.symbols('u w')
for lo,hi in ((q('0'),q('.04')),(q('.04'),q('.20')),(q('.20'),q('.24'))):
 E=(1+u)*(1+w);D=(lo+hi*u)*(1+w)
 Y=max(q('.26'),q('.46')-lo)+max(q('.26'),q('.46')-hi)*u+w*((q('.51')-q('.254')*lo)+(q('.51')-q('.254')*hi)*u)
 v=Y-q('.49')*D;h=Y+q('.899')*D
 M=36*E-100*D if lo==0 else 34*E-50*D
 A=(q('1.002')*E+q('.039')*D)*(q('6.39')*E+2*D)+q('.0156')*E*E
 rho=q('.45875')**2;T=q('.96875')*v*h-rho*D*E;W=q('.96875')*M*h-A
 Q=h*(A*v-M*rho*D*E);B=q('.9175')*W*(Y+q('.49')*E)*D;N=M*Y*T
 f=q('2.60838')*Y-q('.624458')*D-q('.00472')*E;a=q('4.673')*E+q('.5')*Y;C=q('3.812')*Y
 O=(q('.185')*M*E*T-Q)*(Y-q('.185')*E)+q('.185')*E*B
 P0=(f*f-q('.09216')*Y*Y)*E*E*T-Y*Y*Q
 P1=(N+B+2*Q+q('.576')*E*E*T)*Y-2*a*f*E*T
 P2=(a*a-q('.34')**2*C*C-q('.90')*E*E)*T*Y-2*f*C*E*T-(2*N+B+Q)*Y
 P3=(2*a*C+q('.68')*C*C)*T+N
 PS=4*P3*P1*Y-P2*P2
 out=[]
 for expr,n in ((T,2),(W,2),(O,5),(P0,6),(PS,10)):
  p=s.Poly(expr,u,w)
  vals=[p.coeff_monomial(u**i*w**j)/comb(n,i)/comb(n,j) for i in range(n+1) for j in range(n+1)]
  assert min(vals)>0
  out.append(float(min(vals)))
 print('V283 exact PASS',lo,hi,'T W O P0 PS minima',*out,flush=True)
