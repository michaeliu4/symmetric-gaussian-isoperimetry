# V76. A degree-two angular correction via shifted spectral variance: excluding rank ten on the seventh branch

**Claim.** No smooth compact centrally symmetric convex ordinarily even volume-stable stationary Gaussian core of rank $n=10$ satisfies
\[
 H=u-b,\qquad \tau_{78}\le m\le\tau_{67},\qquad P=j_7(m),\qquad
 .36653\le b\le b_7(m).
\]
The pressure floor is the hypothesis appropriate to G101, not a general fact about stationarity. This is a rank-specific comparison using geometry and a substantial exact polynomial calculation. No free-line stability is used here.

### 1. Returning the angular cost to the scalar inequality

Use V74 §1 as in V75 §2, now with $d=9$, $R=3.189,\beta=R-9/R,\mu=.70,\zeta=.67$, and keep
\[
 a=.57429374,\quad p=.54973359,\quad \bar p=.549734,\quad \sigma=.38866305 .
\]
In particular $a,p$ are the mass anchor and perimeter intercept, **not** those of the radius-R ball. The bounds on $P,\omega=m-a$ are exactly those in V75 §2, with the same $10^{-9}$ reserve. R117–119 apply since $P/m\in[.94221,.95724]$ and $P/(1-m)>1.2913448$ by the seventh-branch endpoint bounds and monotonicity. Thus $r\le17.6$, $u\ge h$, $3-Eq\le C_*$ in these strips:

    b₀       b₁       h       ω₀      C*
    .36653   .38      2.21    0       2.163
    .38      .39      2.13    0       2.198
    .39      .40      2.05    .00038  2.233
    .40      .41034   1.96    .00328  2.272

Instead of the signed correction (75.1), use **(67.1)** with $\Lambda=1,\ U_c=2.95,\ U_*=3.22,\ \eta_*=(U_c-\zeta)/10=.228$. Indeed $U^2\le9+bU$ gives $U<3.22$ and $D=(1-Eq)/b\ge 1/U>.31$. The premise (67.2) has constants $(A,B,C',\gamma_0,\gamma_1,\delta')$ specified in the [companion exact verifier](V076-chi7-rank-10-replay.py), where $C'$ denotes the coefficient of $D-.4$. The full call to (67.2) uses
\[
  \max(.31,3z+1/z-b_1-2/b_0)\le D\le(C_*-2)/b_0 .
\]
The six bounding knots per row in the data enclose the outer interval and the two switches of this maximum, checked by direct substitution. At each endpoint expression in D multiply (67.2) by $z(1+z^2-b_1z)^2$, and use degree-16 Bernstein coefficients splitting at interior hundredths. Their common lower bound is $.0000048$; also $-.1864<C'\le0,\ \delta'\ge0$ and $C'+b_1U_*^2/(2n)>.1863$. (The constants are read as exact decimals.)

Consequently replace $B\{G+(u-R)^2\}$ in V74's $u\mathcal A$ by
\[
 {\cal B}(u)=A+B(u-U_c)+C'\left(2/U_c-u/U_c^2+
                2(u-U_c)^2/(b_1U_*^2)-.4\right).
\]
The replacement of P by $\bar p$ is made **after averaging**, since $E{\cal B}\ge\|(T-\zeta N)^\circ\|^2\ge0$. The new cost has no b dependence within each strip. Thus V72's chord correction still applies. Take the non-knot conventions $C=1,\ d_b=b+c_{56}+(b-\beta)c_{55}$ and
\[
 {\cal K}=\{(0,1/8),(1/36,17/144),(1/12,1/9),(1,1/9)\}
\]
from the tangents at $0,1/18,1/9$ to $K^2+(1-K)^2/8$. Use V72's fields with the dimension changes in V74 §1. Here $0<\theta<1$, $.05<\alpha<.12$, $13<\lambda<23$, and $v=.0003$ in every row. We get (72.3) with these conventions.

### 2. Reproducible signs

Read the first array in each row of the verifier as $[b_0,h,b_1,\omega_0,[C_*,\text{six knots},\text{six price constants}]]$ and the remaining two integer arrays as in V72. As in V75 use $t(r+3)^{24}u(Q_c-10^{-6})$ and the degree $(128,8)$ test (largest radial degree at most $2(47+2+12)+2=124$). At integer seeds $y=2,\ldots,18$, take the intersection of $[y-.5,y+.5]$ with $[h,17.6]$. Use
\[
 g=e^{-t/2}/384,\quad L=r^{10}g,\quad W=F_{10}(r)-a .
\]
Use the same degree-37 jet, taking initial exponential series through term 139 for $y\le3$ or 849 otherwise, CDF by integrating with $y^{10}/(10+2j)$, fractional rounding to 75 decimal places. First omitted terms before rounding are below $10^{-113}$ in g and $10^{-104}$ in W. By the V72 derivative estimate applied to $17.6^{10}\cdot37!!/(384\cdot38!\cdot2^{38})<4.3\cdot10^{-25}$, both approximation errors are below $10^{-23}$. Here $|s|<2.81,\ |s'|<1.02,\ |e|<1.25$ in V72 notation; summing absolute coefficients bounds $(|\phi|,|\Psi|,|\psi|)$ by $(1400,8,17)$, their r derivatives by $(3100,16,45)$ and u derivatives by $(51,.36,.84)$ respectively. Thus $|\mathcal D|<10^9$ on these cells; both its L,W derivatives are below 10. Even the coarse sensitivity $10^{16}$ for $Q_c$ costs less than $10^{-6}$ in the transfer.

Use the signed integer lower transforms and bisections exactly as in V75, without any imposed zeros. Initial j tests 35,088 per row, maximum depths (j,r) respectively $(5,2),(5,1),(4,1),(4,0)$. No v or coefficient failures. Hence $Q_c>0$ everywhere for the endpoints, so $Q>0$ by the same interpolation, contradicting (72.3).

**Internal audit.** The coordinator checked the pressure/hazard bounds, support caps and signed affine spectral-price assembly, and independently reran all four exact pressure strips ([replay output](V076-chi7-rank-10-replay.out)). The shape reduction and exact signs concern rank-ten contacts only; dimension eight is not proved by this file.
