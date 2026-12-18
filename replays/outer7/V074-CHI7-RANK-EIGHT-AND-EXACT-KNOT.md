# V074. A reusable adjacent-knot comparison, applied to rank eight against the seven-ball

**Statement.** With V72's ordinary even volume stability and smooth compact centrally symmetric convex stationarity in $\mathbb R^8$, $H=u-b$, suppose
\[
 \tau_{78}\le m\le\tau_{67},\qquad P=j_7(m),\qquad 0<b\le b_7(m).
\]
Then the core is the centered eight-ball at $m=\tau_{78}$. This addresses one effective rank in G101's proposed seventh-branch comparison. It uses no free-line stability but does require convexity. It uses a substantial exact arithmetic certificate for a scalar inequality; it is not a proof for arbitrary competitors.

## 1. General form of the knot gauge

Here is the dimension-dependent recipe for V72. In rank $n=d+1$, at a reference ball of radius $R$ put $a=F_n(R)$, $p=\rho_n(R)$, $\beta=R-d/R$, $L=r\rho_n(r)$, $W=F_n(r)-a$. Suppose $0\le\omega=m-a$ and
$P\le p-(\sigma+\epsilon)\omega-\tfrac32\omega^2$, $\epsilon>0$.
Keep V72's definitions of $A,u,H,G,t,K,\phi,\Psi,\psi,\mathcal G,\mathcal D,Y,\eta,v,w,\theta,M,Q,Q_c$, changing the divisor 14 in the constant of $\Psi$ to $2n$ and replacing each divisor 7 in the definition of f by n. The choice of the radial support terms in the three angular fields is unrestricted; linear terms are used here. In particular
\[
 f=(1-b\zeta)(W-L/n+Rp/n)-\zeta(tL/u-R^2p)/n,
 \qquad Z=\phi-\alpha f .
\]
Use V70 §2 (R107) with arbitrary admissible $\zeta$ to obtain the price
\[
 \|(T-\zeta N)^\circ\|^2\le B E[G+(u-R)^2].
\]
Given $\bar p\ge P$, replace the angular cost by
\[
\begin{aligned}
 u\mathcal A={}&u^2\{2\phi W-W^2-2\omega(\phi-CW)\}
 -\frac{\mathcal G(\phi_r,\phi_u)}{4(n+2)}\\
 &-\frac{(n+4)\lambda}{2(n+2)(\lambda-1)}
 \left\{\frac{\mathcal D^2}{1-\mu}+
           \frac{2n}{\mu}\mathcal G(\Psi_r-u\psi,\Psi_u)\right\}
 -u L\frac{n+4}{4n}\lambda\alpha^2\bar p B\{G+(u-R)^2\}.
\end{aligned}
\]
Indeed R97 gives $\|\Pi_2 f\|^2=(n+2)P^2\|(T-\zeta N)^\circ\|^2/(2n)$, so V71 and the degree-four gap give $P E[\mathcal A/L]\le(2C-1)\omega^2$ exactly as before. The lower support parabola $K^2+(1-K)^2/(d-1)$ has the tangents at $0,1/(2d),1/d$, giving the four vertices
\[
 (0,1/(d-1)),\
 (1/(4d),(2d-1)/(2d(d-1))),\
 (3/(4d),1/d),\
 (1,1/d).
\]
The expression is concave between these vertices after restriction to each linear segment, since the $\mathcal G$ and $\mathcal D^2$ penalties are convex in K. This gives (72.3) with $\epsilon$ in place of $10^{-9}$ under V72's conditions on the multipliers and $\omega_0$. No other dimension-dependent signs change.

In the strip starting at $\beta$, enforce $Y(R)=v(R)=v'(R)=\phi(R,R)=0$, $C=(d/dr)\phi(r,r)|_{r=R}/p$, and $d_b=\beta+(b-\beta)Y'(R)/p\le \sigma$. The spherical pressure correction and $\Psi$ shift in V72 guarantee the same **double zero throughout the strip** after temporarily removing $u(\sigma-d_b)\omega$. The point is to charge the quadratic harmonic only in proportion to $|x-R\nu|^2$, and then to let support tilt itself adjust the gradient cost away from the round comparison. This mechanism works at any adjacent knot where the resulting pointwise and pricing inequalities can be supplied. It does not assert their automatic validity in untested dimensions.

## 2. Inputs at the seven-eight switch

Take $n=8,d=7,a=\tau_{78},R=r_8(a),\ \sigma=.38866306,\ \bar p=.549734,\ \epsilon=10^{-9}$. The knot check below and G101 give
\[
 .37990<\beta<.37991,\quad .549733<p<\bar p,\quad
 \sigma+\epsilon<b_7(a)<.38867,\quad 0\le\omega<.00643 .
\]
By S59 as in V72, $\beta\le b\le b_7(\tau_{67})<.41034$. Also $3<-j_7''=(1+6/r_7^2)/j_7<3.40$ on the arc, so the required bound for P follows and $\omega\ge .29(b-.38867)_+$. Apply R117 and R118 (in particular $.94221<P/m<.95724$) to obtain $r\le15.3$ and $u\ge h$ in the two rows:

    row   b₀     b₁       h     ω₀
     1    β      .40     2.05   0
     2   .40     .41034  1.96   .00328

By the increasing exterior hazard, $P/(1-m)\ge p/(1-a)>1.2913448$, so R119 gives
$3-Eq\le 2.134,2.170,2.206,2.241,2.245$
on the auxiliary strips with endpoints $.3799,.38,.39,.40,.41,.411$. The S80 eigenvalue z in V70 §2 therefore satisfies $3z+1/z\le b+(3-Eq)/b<6.101$, by using the upper endpoint of b in the first term and lower endpoint in the other. Thus $.179<z<1.86$.
With $\zeta=.74$, $\eta_*=(R-\zeta)/(R^2-bR+1),\ c=(\zeta+\eta_*)/R$, both $2c-b\eta_*$ and $2\eta_*-bc$ are positive. At the two z endpoints
\[
 \frac{(cz-\eta_*)^2}{1-bz+z^2}<.042748,\ .041879
\]
respectively (use $.411$ for b in the denominator, $.411,.3799$ respectively in the numerator). By V70 §2 this gives the needed $B=.043$.

Use $\mu=.70$ and the two integer rows in V74-replay in place of the three V72-replay rows, with exactly the V72 scaling and $s=4(r-R)/(r+3)$. In the first row $Y'(R)/p\in(.338,.340)$, $C\in(1.03,1.05)$ and $d_b<.387<\sigma$. In the other row $C=1$ and $d_b=b+c_{56}+(b-\beta)c_{55}$. Both rows have $0<\theta<1,\ 2<\lambda<13,\ 0<\alpha<.15$. The first uses $\omega_0=0$ and $\theta(2C-1)<1.3$; the second uses $2\omega_0\omega-\omega_0^2\le\omega^2$. Thus (72.3) applies when v is nonnegative, as checked below.

## 3. Enclosures and transfer

Use
\[
 R_0=2.8425131942320701928118988761091603157514654763730377,\qquad
 R_0<R<R_0+10^{-52}.
\]
To check the enclosure, at $y_i=R_0+i\,10^{-52}$ for $i=0,1$, bracket $F_7^{-1}(F_8(y_i))$ within $10^{-58}$ on each side of
\[
 2.651517878994099645788268303997248678910451908815134998035564+i\,10^{-52}.
\]
The opposing CDF gaps each exceed $5.4\cdot10^{-59}$ in magnitude, and $\rho_8(y_i)-\rho_7$ on the brackets belongs to $(-4.96,-4.93)\cdot10^{-56}$ and $(4.31,4.33)\cdot10^{-55}$ respectively. Use exponential Taylor indices 139 and 140 and the same Machin bounds as V72. The rank-seven crossing facts in G101 yield the assertions.

Use the V72 §3 verification with these changes. Now $g=e^{-r^2/2}/48$, $L=r^8g$, $W=\int_R^r y^7g(y)\,dy$, so use $c=1/48$, $y^8/(8+2j)$ in the W seed sum, and $p=R_0^7g_0(R_0)$. Use the [exact checker](V074-chi7-rank-8-replay.py)'s rational anchor and $N=139$ or 659 in the seed sums, the latter at $y\ge4$. In the initial directed cells of row 1 replace $9/4$ by $5/2$; terminate the outer cells in both rows at $y=15,\ r=15.3$. As in V72 retain degree 37 for g, bidegree $(128,8)$ for $t(r+3)^{24}u(Q_c-10^{-6}T_*)$ and the signed lower transforms. In particular both $W_*$ and $L_*$ have degree at most 45 and the squared gauge after clearing denominators fits these degrees. There are no failed v tests or j blocks, with counts and maximum halving depths
\[
 (33024,2),\qquad(28896,4),
\]
and no radial subdivision. As in V72, v is bounded below by $10^{-5}s^2$ and $10^{-5}$ respectively. The only imposed zeros are the two structural coefficients at $j=0$ for each directed $R_0$ cell in row 1 with $\omega=0$.

For clarity about the small change of scale in the perturbation argument, the bound on the 38th derivative of g is now $37!!/48$ before the negligible normalization change. Seed errors in g are below $10^{-71}$; those in W below $10^{-51}$ by the same Taylor and rounding bounds. Against the analytic reference normalized at $R_0$ the resulting L and W errors are $<10^{-26}$, or $<10^{-26}(r-R_0)^2$ on the two knot cells. Here use $16^8(37!!)/(48\cdot38!\cdot 2^{38})<5.11\cdot10^{-27}$ and on knot cells $r\le3$, with zeros of order two preserved by the same monomial rounding. Elsewhere in row 1 $|r-R_0|>.15$.

Use polydisks of radius $.0001$ (not $.0005$) for the variables $\kappa,g(R),r_0,u_0$ of V72 §4, so $|p|>.35$ even though $g(R)$ is now about $.000367$. This follows from $|R|>2.84,\ |g(R)|>.000266$. Here $|r|,|u|<16,\ \Re r,\Re u>1.9,\ |\Im r|<.003,\ |L|<3,\ |W|<25$ by integrating along a straight segment and bounding $|r|^8 e^{-\Re(r^2)/2}$ by $1.001\cdot 8^4 e^{-4}$. With $|s|<2.75,\ |s'|<1,\ |e|<1.2$, the two rows give by coefficient absolute sums
\[
 |\phi|<1200,\quad |\Psi|<18,\quad |\psi|<11,\qquad
 |\phi_u|<36,\quad |\Psi_u|<.7,\quad |\psi_u|<.5
\]
and the r derivatives have bounds $6000,110,70$ respectively. The four radial coefficient functions and their first derivatives are bounded by $10^6$; $|\mathcal D|<10^8$. These give a combined L,W sensitivity $<10^{15}$ and an absolute bound $10^{25}$ for the analytic test and its row-1 remainder. Thus the seed perturbation costs less than $10^{-9}T_*$ and the mixed parameter/twice-diagonal derivative is bounded by $2\cdot10^{37}$ by Cauchy. Varying $\kappa,g(R)$ by less than $3\cdot10^{-52}$ each and integrating on and off the diagonal as in V72 gives a further error below $10^{-9}T_*+10^{-12}\omega u$, where $T_*$ is evaluated in the original $(r_0,u_0)$ coordinates. The zero and the first diagonal derivative vanish at every intermediate parameter once $u(\sigma-d_b)\omega$ is removed. This completes the transfer, forcing $\omega=0$ and $r=u=R$ identically by (72.3), as asserted.

**Independent audit:** Rank and Geometry cold-read the support and price bounds, true-knot transfer and degree-eight certificate. The coordinator independently reran both strips, matching the [exact output](V074-chi7-rank-8-replay.out), and reproduced the [directed knot bracket](V074-chi78-independent-knot.py) with exact [signs and output](V074-chi78-independent-knot.out). No rounding is used in place of the double zero at the genuine tie.
