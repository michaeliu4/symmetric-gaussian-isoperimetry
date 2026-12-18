# V77. Eighth-branch comparison in rank nine

**Scope.** Assume a smooth compact centrally symmetric convex stationary Gaussian core of effective rank nine with ordinary even volume stability and
\[
 H=u-b,\qquad \tau_{89}\le m\le\tau_{78},\qquad
 P=j_8(m),\qquad 0<b\le b_8(m).
\]
Then it is exactly the centered nine-ball at $m=\tau_{89}$. This assumes the rank-nine angular, pressure and support inputs described below; as a contact comparison it does not require the eighth branch to have been initialized or to hold in higher ranks. The scalar signs use substantial exact arithmetic.

## 1. Geometry

Use V74 §1 in dimension $n=9,d=8$ together with the signed trace credit V75 §1. The knot parameters are
\[
 a=\tau_{89},\ R=r_9(a),\ p=j_9(a),\ \beta=R-8/R,\quad
 \sigma=.36251479,\quad\epsilon=10^{-9},\quad \bar p=.551636 .
\]
By the knot brackets below and V74's brackets for the other endpoint,
\[
 .35531689<\beta<.35531690,\quad
 .3625147928<b_8(a)<.3625147929,\quad b_8(\tau_{78})<.37991 .
\]
Hence $3<b_8'=(1+7/r_8^2)/j_8<3.43$ and
\[
 \omega=m-a\in[0,.00513],\quad \omega\ge .29(b-.36252)_+,\qquad
 P\le p-(\sigma+\epsilon)\omega-\tfrac32\omega^2.
\]
At this endpoint S59 gives $b\ge\beta$. Also $.95723<P/m<.96920$ and $P/(1-m)>1.2804034$ by monotonicity and the endpoint bounds. Invoke [R121–123's eighth-branch support/trace estimates](RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md): $r<17.3$, and $u\ge 2.13,2.05$ and $3-Eq\le 2.170,2.204$ on the two strips below. We use only the weaker supports specified here, including $r\le18.2$.

    row  b₀    b₁        h      ω₀       ξ
    1    β     .37       2.02   0        0
    2    .37   .37991    2.05   .0021    .10

With $z$ as in R107, $3z+1/z\le b+(3-Eq)/b<6.478$ (use the bounding endpoint separately in each term), giving $.15<z<2.1$. Take $\zeta=.75$, $\eta_*=(R-\zeta)/(R^2-bR+1)$ and $c_*=(\zeta+\eta_*)/R$. Both $2c_*-b\eta_*,2\eta_*-bc_*$ are positive. At the two z endpoints
\[
 (c_*z-\eta_*)^2/(1-bz+z^2)<.042856,\ .043305
\]
respectively (use $.38$ in the denominator, and $.38,.35531$ respectively in the numerator). Take $B=.044$. In V74's angular comparison use $\mu=.70$, and the price $\mathcal B$ of (75.1) with this B and the displayed $\xi$. In particular the trace shift is used **only** in the second strip. The shift is affine in b, so V72's pressure chord suffices in both strips.

In the [companion exact verifier](V077-chi8-rank-9-replay.py) take $[b_0,h,b_1,\omega_0,\xi]$ in the first array (0 denotes $\beta$ in row 1). Use the remaining arrays with V72's conventions, changing dimension as in V74 §1. Thus $K,\ell$ vertices are $(0,1/7),(1/32,15/112),(3/32,1/8),(1,1/8)$; in row 1,
\[
 .323<Y'(R)/p<.325,\quad C\in(1.05,1.052),\quad
 d_b=\beta+(b-\beta)Y'(R)/p<.3601<\sigma .
\]
There $Y(R)=v(R)=v'(R)=0$ and $\theta(2C-1)<1.3$. In row 2, $C=1$, $d_b=b+c_{56}+(b-\beta)c_{55}$. Both rows have $0<\theta<1,\ 13<\lambda<16,\ 0<\alpha<.11$. This gives (72.3) subject to the v signs below.

## 2. Rational enclosure and scalar verification

Use
\[
 R_0=3.011659596728689179279355859120997148643030481633119034475603,
 \qquad R_0<R<R_0+10^{-60}.
\]
For a direct bracket check, at $y_i=R_0+i10^{-60}$, $i=0,1$, enclose $F_8^{-1}(F_9(y_i))$ within $10^{-66}$ on either side of
\[
 2.8332103077355073351686317150410117325178939791436433200279551939346776226
       + i10^{-60}.
\]
The opposing CDF gaps exceed $5.51\cdot10^{-67}$ in magnitude; the density gaps $\rho_9(y_i)-\rho_8$ on these brackets lie respectively in $(-3.374,-3.372)10^{-63}$ and $(5.97,5.98)10^{-64}$. Check with V72's Machin enclosures and exponential orders 139 and 140. By the adjacent crossing facts the claimed brackets follow.

Follow V72 §§3–4 using the $n=9$ seed constants from V75:
\[
 g=\sqrt{2/\pi}\,e^{-r^2/2}/105,\quad L=r^9g,\quad W=\int_R^r y^8g(y)\,dy .
\]
Use exponential sums through index 139 below 4 and 849 otherwise, and the CDF term factor $y^9/(9+2j)$. The anchor coded as $.5691707222185276413118728935851370106729996655255982202569347778396858867$ differs from a by less than $10^{-72}$. In row 1 the first three directed cells with seeds are
\[
 (h,2.6;2.1),\quad (R_0,2.6;R_0),\quad(R_0,3.5;R_0).
\]
In row 2 use $(h,2.5;2),(2.5,3.5;3)$. Continue at integer seeds 4 through 18 with radius .5, terminating at 18.2. Test $t(r+3)^{24}u(Q_c-10^{-6}T_*)$ by the signed bidegree $(128,8)$ transform with radial bisection as in V75. Here $T_*=(r-R_0)^2+r-u$ in row 1 and 1 otherwise. As in V74, in the directed anchor cells of row 1 impose only the two exact zero coefficients at $j=0$ for $\omega=0$: after removal of $u(\sigma-d_b)\omega$ the diagonal value and derivative vanish identically by the knot construction. The initial j tests and maximum depths (j,r) of the accepted blocks are
\[
 (37152;3,0),\qquad(35088;7,2).
\]
No failed coefficients. Also $v\ge10^{-5}s^2$ in row 1 and $v\ge10^{-5}$ in row 2.

## 3. Error and true-knot transfer

Use the same analytic reference and perturbation as V72 §4 with the indicated powers changed. The seed errors relative to that reference are below $10^{-71}$ in g and $10^{-59}$ in W by the alternating exponential bound, rational rounding, and $|R-R_0|<10^{-60}$. For the Taylor recurrence use
\[
 18.2^9 \cdot .00761\cdot37!!/(38!\cdot 2^{38}) <9.6\cdot10^{-26}.
\]
Thus the L,W errors are below $10^{-24}$, or $10^{-24}(r-R_0)^2$ on the knot cells by the preserved order-two vanishing and $r\le3.5$. On other row-1 cells $|r-R_0|>.4$.

For the transfer $r=h+\kappa(r_0-h),\ u=h+\kappa(u_0-h),\ \kappa=(R-h)/(R_0-h)$ use polydisk radii $10^{-5}$ in $\kappa,g(R),r_0,u_0$ as in V72. This gives $|p|>.45$ since $g(R)>.0000815$ at the center. We have $|r|,|u|<18.22$, $\Re r,\Re u>2$, $|\Im r|<.001$ and $|L|<3,\ |W|<25$ by integrating on the straight segment and bounding $|r|^9e^{-\Re(r^2)/2}$ by $1.001\cdot9^{9/2}e^{-9/2}$. Also $|s|<2.87,\ |s'|<1.02,\ |e|<1.20$ in V72's notation. Absolute coefficient sums give bounds
\[
 (|\phi|,|\Psi|,|\psi|)<(1100,14,12),
 \quad(|\phi_u|,|\Psi_u|,|\psi_u|)<(43,.70,.57)
\]
and the r derivatives are below $(2500,32,32)$. The radial coefficient functions and their first derivatives are bounded by $2\cdot10^6$; $|\mathcal D|<10^9$ with L,W derivatives below 10. These give a combined L,W sensitivity below $10^{16}$ and total analytic bound $10^{26}$ for the comparisons and the row-1 remainder.

Consequently the jet errors cost below $10^{-7}T_*$. The mixed parameter/twice-diagonal derivative is bounded by $2\cdot10^{41}$ by Cauchy. The change in $\kappa,g(R)$ is below $3\cdot10^{-60}$ each; $R>R_0$ so this map covers the original interval. Integrating on and off the diagonal as in V72 §4 costs less than $10^{-9}T_*+10^{-12}\omega u$. The structural zero is preserved for the row-1 remainder throughout this argument. Therefore by (72.3) only $\omega=0,\ r=u=R$ identically is possible. This proves the comparison.

**Independent internal audit.** The coordinator verified the directed rational knot enclosure, the exact support/curvature input bounds for both pressure strips, and the two complete Python signs ([output](V077-chi8-rank-9-replay.out)); Rank cold-read the analytic transfer and reran the [independent BigInt verifier](V077-chi8-rank-9-independent.js) ([output](V077-chi8-rank-9-independent.out)). The prospective eighth branch itself is not initialized by this result.

