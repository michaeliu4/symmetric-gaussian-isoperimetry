# V75. A signed trace credit at the seventh branch: exclusion of rank nine

**Scope.** Let a smooth compact centrally symmetric convex ordinarily even volume-stable stationary Gaussian core in rank 9 have mass m, perimeter P, $H=u-b$ with outward normal, and
\[
 \tau_{78}\le m\le\tau_{67},\qquad P=j_7(m),\qquad
 .37266\le b\le b_7(m).
\]
No such core exists. The lower pressure here is a hypothesis from G101's prospective contact aperture. The method uses V70–72, V74 §1, R117–119, and a substantial exact polynomial certificate, not a computer-free comparison.

## 1. An affine repayment from the discarded trace

In R107/V70 notation take **any** comparison radius $R>0$ (no requirement that this be the quantile or the same-pressure sphere) and shift $\zeta<R$ satisfying the R107 conditions. For $z$ in the S80 eigenvalue interval put
\[
 \eta_*=(R-\zeta)/(R^2-bR+1),\qquad
 B\ge\frac{((\zeta+\eta_*)z/R-\eta_*)^2}{1-bz+z^2},\qquad
 U_b^\circ=\zeta+n\eta_* .
\]
Then the R107 proof, retaining the trace, yields
\[
 \|(T-\zeta N)^\circ\|_F^2+
       \frac{(U-U_b^\circ)^2}{n}
 \le B E[G+(u-R)^2].
\]
Indeed the left is exactly $\|T-\zeta N-\eta_* I\|_F^2$, the uncentered square estimated by R107's diagonal interpolation. For $b\in[b_0,b_1]$ write
\[
 J_0=R^2-b_0R+1,\quad
 V_b=\zeta+\frac{n(R-\zeta)}{J_0}+
            \frac{nR(R-\zeta)}{J_0^2}(b-b_0).
\]
Convexity gives $U_b^\circ\ge V_b$. Thus for **any** $\xi\ge0$,
\[
 \|(T-\zeta N)^\circ\|_F^2\le E\,\mathcal B,\qquad
 \mathcal B=B\{G+(u-R)^2\}
              +\frac{2\xi(u-V_b)+\xi^2}{n}.
 \tag{75.1}
\]
This is the tangent to the discarded negative square. There is no need for $\mathcal B$ to be nonnegative pointwise, since its expectation is nonnegative. In V74's $u\mathcal A$ replace $B\{G+(u-R)^2\}$ by $\mathcal B$. The angular bound remains valid because replacing $P$ by $\bar p$ in this cost is made **after** integrating, and the new term is affine in pressure. This preserves endpoint interpolation. It is particularly useful when the mean support is noticeably below the comparison radius.

## 2. Two strips and exact signs

Apply V74 §1, taking $n=9,d=8,\zeta=.77,\mu=.70$, and now choose independently
\[
 a=.57429374,\quad R=3.021,\quad p=.54973359,\quad
 \bar p=.549734,\quad \sigma=.38866305,\quad \beta=R-8/R .
\]
Here $a,p$ are **not** the mass and perimeter of the comparison sphere. In the formulas $W=F_9(r)-a$ and $\omega=m-a$; p is the upper support intercept in (72.1). From V74's endpoint checks and $3<b_7'<3.40$ on the slightly enlarged arc,
\[
 0\le\omega\le.00643,\qquad
 \omega\ge .29(b-.38867)_+,\qquad
 P\le p-(\sigma+10^{-9})\omega-\tfrac32\omega^2 .
\]
Indeed $0<\tau_{78}-a<10^{-9},\ j_7(\tau_{78})<.5497335781$, $b_7(\tau_{78})>.388663063$, so $j_7(a)<p$ and $b_7(a)>\sigma+10^{-9}$. R117 and R118 give $r\le16.5$ and $u\ge h$ in the following rows:

    b₀       b₁       h      ω₀       ξ
    .37266   .395     2.05   0        .090
    .395     .41034   1.96   .00183   .205

R119 applies as in V74 and gives $3-Eq\le2.150,2.186,2.221,2.256,2.259$ on auxiliary pressure strips with endpoints $.37266,.38,.39,.40,.41,.411$. Thus $3z+1/z\le b+(3-Eq)/b<6.15$, so $.177<z<1.88$. With $c=(\zeta+\eta_*)/R$ both $2c-b\eta_*,2\eta_*-bc$ are positive. The two endpoint ratios in §1 are bounded by $.039018,.039347$, using $b=.411$ for the denominator and respectively $.411,.37266$ for the numerator. Use $B=.0394$.

The [companion exact replay](V075-chi7-rank-9-replay.py) specifies V72's integer arrays with the **non-knot** conventions in both rows: $C=1,\ d_b=b+c_{56}+(b-\beta)c_{55}$. The shifts using $Rp,R^2p$ in f and $R^3(b-\beta)a_{16}/(2n)$ in $\Psi$ are constants on each angular sphere; no tangency properties are used. Use $Q_c$ exactly as in V72 with the dimensions as in V74 §1 and the signed trace cost (75.1). The K, $\ell$ vertices are $(0,1/7),(1/32,15/112),(3/32,1/8),(1,1/8)$. All $\theta\in(0,1)$, $\alpha\in(0,.15)$, $\lambda\in(2,13)$.

Use V72's non-knot sign test, setting $g=\sqrt{2/\pi}\exp(-t/2)/105,\ L=r^9g$; use the termwise CDF sum with $y^9/(9+2j)$ and subtract a. Use the same rational approximation to $\sqrt{2/\pi}$ as V72, indices 139 or 729 (the latter at integer seeds at least 4), and keep the same degree-37 recurrence for g. Take cells $[\max(h,y-.5),y+.5]$ at $y=2,\ldots,16$. No anchor correction or imposed zero is used. The bidegree $(128,8)$ still suffices: L and W are represented by polynomials of degree at most 46 and the largest squared term after clearing denominators has degree at most $2(46+2+12)+2=122$ in r. Use the V72 signed lower transforms for
\[
 t(r+3)^{24}u(Q_c-10^{-6}).
\]
When the j tests alone are inconclusive, halve in the r direction by the same integer de Casteljau lower rounding and repeat on both halves. The two rows give 30,960 initial j tests each, maximum depths (j,r) respectively $(5,2),(6,0)$, no failed tests and $v\ge10^{-5}$.

For explicit error control the exponential seed truncation errors before scaling are below $10^{-120}$ by the alternating estimate, with CDF errors below $10^{-110}$. The seeds after normalization and rounding have errors $<10^{-72}$. The derivative estimate and recurrence as in V72 give errors below $10^{-24}$ in L,W on every cell, using $17^9\cdot.008\cdot 37!!/(38!\cdot2^{38})<10^{-25}$. Here $|s|<2.8, |s'|<1.1, |e|<1.22$, and the angular coefficient sums give $|\phi|<1200,\ |\Psi|<16,\ |\psi|<10$, with r derivatives below $6000,110,70$ and u derivatives below $36,.6,.4$. In fact $v=.0003$ throughout, and $|\mathcal D|<10^9$ by substitution. The combined L,W sensitivity of $Q_c$ is below $10^{16}$ (the L,W derivatives of $\mathcal D$ are below 10). Thus the transfer costs below $10^{-8}$. Since all parameters here are rational and the angular-price correction is affine in b, no additional root transfer is needed. The resulting strict positivity contradicts (72.3), proving the stated exclusion.

**Internal check.** The coordinator independently reran the Python replay ([output](V075-chi7-rank-9-replay.out)); Rank independently cold-read the proof and reproduced both directed signs using a [standalone BigInt verifier](V075-chi7-rank-9-independent.js) ([exact output](V075-chi7-rank-9-independent.out)). The two strips have no assumed zeros and do not assert a fixed-ambient dimension-nine theorem.
