from fractions import Fraction as F
from math import isqrt
def lo(x): return F(isqrt(x.numerator*10**24//x.denominator),10**12)
def up(x): return lo(x)+F(1,10**12)
p=F('.22')
for row in """0.001 0.064 0.246 0.474 0.4685 0.48775
0.005 0.076 0.267 0.4734 0.468 0.48765
0.01 0.085 0.282 0.4727 0.4674 0.48755
0.02 0.098 0.302 0.471 0.466 0.4874
0.04 0.117 0.329 0.469 0.464 0.487
0.06 0.132 0.349 0.466 0.461 0.4867
0.08 0.145 0.365 0.463 0.459 0.4863
0.1 0.157 0.378 0.461 0.457 0.4862
0.15 0.183 0.406 0.454 0.45 0.4855
0.2 0.205 0.427 0.447 0.443 0.4846
0.25 0.22 0.442 0.439 0.436 0.4838
0.316 0.238 0.458 0.426 0.424 0.4826""".splitlines():
 T,z,M,d,e,t=map(F,row.split())
 L=min(F('1.211')*T,max(F('.1'),F('.981')*T))
 R=min(T,F('.081')+F('.205')*L)
 H=L+up(L*R/F('.9516'))
 v=(up(L)+up(R/F('.9516')))**2/2
 N=(F('2.374')*T+p*H)/F('1.725')
 n=(4*T/3+p*H)/F('1.725')
 X=p*p*(1+L); Q=1-X
 Y=n+((min(F('1.185'),1+T)+p*up(n*v/Q))/(2*lo(Q)-1))**2
 assert 11*p*p*v<Q-z and p*p*v<z and Y*(1-2*z)>F('.62')*T*z
 Zup=p*(up(F('.62')*T)*(up((1-p*p*v)*(1-2*z))+p*up(2*v*z))+up(Y*z))
 Mup=up(z*(1-z)*(1-p*p*v))+z*p*up(v)
 H0=11*p*p*v
 f=lambda x:(p*p*N*(Q-z)+F('1.1')*(Q-H0)*x*x)/(Q-z-H0)
 margins=[z-Zup,M-Mup,1-(2+X)*t-X*f(p*t)/F('.846'),t-f(p*t)-d,
          F('.336')+F('.3')*t-f(p*t)-e,F('.336')+F('.3')*M/p-f(M)-e]
 assert min(margins)>F('.000025')
 print(float(T),*[round(float(x),10) for x in margins])