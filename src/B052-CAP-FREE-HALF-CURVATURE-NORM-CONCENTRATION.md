# B052. Analytic half-core curvature-norm concentration, without a pointwise cap

This is a necessary condition, not a nonattainment proof. Assume the finite dimension-free half-winner setting of [T124–125](T124-125-INVERSE-NORMAL-REGRESSION.md). With \(s=|A|\), pressure \(b\in(0,.06454)\) in \(H=x\cdot\nu-b\), and normalized Gaussian surface average \(E\), put
\[
 X=1-E s^2,\quad p_3=\operatorname{tr} A^3,\quad
 \zeta=E p_3,\quad G=E (s-1)^2(s+1).
\]
Then, with no bound on the largest principal curvature and no dependence on dimension,
\[
                 \zeta < 7.7325 b,\qquad
                 0\le X<9.60 b^2,\qquad
                 G<18.23 b^2 .
\]
In particular \(\|s-1\|_{L^2(d\bar\gamma_\Sigma)}<4.27 b\), where the surface measure is normalized to probability. The weighted estimate also charges the upper tail at cubic order.

By T125.2 and the unreplaced \(b E \operatorname{tr} A^3\) in the Cauchy estimate for T124.2, set \(r=X/(b\zeta)\in[0,1.241]\); then
\[
  G=E s^3-E s+X\le X+\sqrt{Xb\zeta},\qquad
  G/\zeta\le b(r+\sqrt r).
\]
The division is legal since \(A\succeq0\) and the compact core is not flat. On the exterior side let \(J=E\sum_i\kappa_i^3/(1+\kappa_i)\); T124.4 gives \(3.093b>1.329X+J\). Since each \(0\le\kappa_i\le s\) and \(p_3\le s^3\), Cauchy gives
\[
 J\ \ge\ \frac{\zeta}{2}
          -\frac12 E\!\left[p_3\,\frac{(s-1)_+}{s+1}\right]
     \ \ge\ \frac{\zeta-\sqrt{\zeta G}}2 .
\]
Indeed \(p_3(s-1)_+^2/(s+1)^2\le(s-1)^2(s+1)\).

For \(z=\sqrt{br}\in[0,.284]\), \(b(r+\sqrt r)\le z^2+.255z\). We claim
\[
 \sqrt{z^2+.255z}<.2+2.658 z^2 .
\]
The difference of the squares on the right and left is the strictly convex polynomial
\[
 P(z)=.04-.255 z+.0632 z^2+2.658^2 z^4 .
\]
Its supporting line at \(z=.2\) has value \(.0028319424\) there and slope \(-.003641152\). This line is still positive at \(z=.284\), so it is positive throughout the required interval. Thus \(1.329br+(1-\sqrt{b(r+\sqrt r)})/2>.40\); the exterior estimate gives \(\zeta<3.093b/.40=7.7325 b\). With \(r\le 1.241\) and \(r+\sqrt r<2.356\), the other two conclusions follow. This uses no new search or computer certificate beyond the stated inputs and elementary rational comparisons.

The estimates concern averaged curvature, not pointwise principal curvature. In particular, they do not contradict the exceptional-set lower bound in [S98i](S98i-QUANTITATIVE-CURVATURE-CONCENTRATION-MEASURE.md). The next issue is coupling the small norm variance to the concentration of particular curvature directions.
