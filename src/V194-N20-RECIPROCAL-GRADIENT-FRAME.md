# V194. A reciprocal-gradient estimate for the position frame at n=20

Use V190 notation, assume the coordinate drift equation and the directional moment \(E\nu_e^4/p^2\le3N_{ee}^2\) of that note. Here the inputs are
\[
\begin{gathered}
 .04965\le\epsilon\le .0577,\quad 1.043\le B\le1.138,\quad .25083<b<.25342,\quad
 p\ge.28,\quad E(p-1)^2\le1.10\epsilon^2,\\
 w=p^{-1}-1,\qquad Ew^2\le .0128,\qquad E|\nabla w|^2\le.0128,\\
 .503(I+2N)\preceq M\preceq2.067 I,\quad N\preceq.241 I,\quad N\preceq .73aM,\quad\Sigma\preceq1.017 I.
\end{gathered}
\]
Then
\[
 \|K\|<2.74,\quad \|K-1.353 I\|<1.401,\quad
 \|K^{-1}\|<2.33,\quad \|K^{-1}-1.29I\|\le1.29.
\]
This is a matrix estimate only.

### 1. The new moment

For any unit position coordinate y, \(\mathscr D y=b\nu_j-y\), \( |\nabla y|^2=1-\nu_j^2\). Pair this equation with \(yw^2\). As \(by\nu_j-\nu_j^2\le b^2y^2/4\), Cauchy gives
\[
 C=Ey^2w^2\le.0128+.254^2 C/4+2\sqrt{.0128 C},\qquad C<.07671.
\]
The same pairing with \(y^{2i-1}\) gives
\(Ey^{16}\le\prod_{i=1}^8(2i-1)/(1-.254^2/[4(2i-1)])<2094546\),
and the shorter products give \(Ey^4<3.08,\ Ey^8<112\).
By interpolation
\[
 Ey^4w^2\le C^{6/7}[2094546(1/.28-1)^2]^{1/7}<1.160,\qquad
 Ey^4/p^2\le3.08+2\sqrt{112\cdot.0128}+1.160<6.635.
\]

### 2. Frame estimates

As in V192 write \(x=\sqrt{N_{ee}/\epsilon}<2.204\) for a unit e. Thus
\[
 \|e^\top\Delta\|\le.0577\sqrt{1.10}(3\cdot6.635)^{1/4}x<.128x
\]
by the V190 directional Cauchy estimate (read non-strict at zero). Also
\(\Sigma\succeq I-(1-b/.73)N\succ.841I\). Covariance gives the norm bound
\(\|K\|\le\sqrt{.241/(.04965\cdot.841)}+.128(2.204)/.841<2.74\).
Similarly, from \(\Sigma=I-N+B\epsilon M\) and \(B\epsilon\le.066\),
\[
 \|K-1.353 I\|\le
 \frac{\max\{2.067-1.353(.759+.04965\cdot1.043\cdot2.067),
 1.353-(1-.066\cdot1.353).503\}+.128\cdot2.204}{.841}<1.401.
\]
For \(m=e^\top Me\ge.503+.0499479x^2\), the second chord as in V192 gives
\[
 \|\Sigma e\|\le[1+1.858(1-.04965x^2+.066m)-.841\cdot1.017]/2<
 2.33(m-.128x)\le2.33\|K\Sigma e\|.
\]
The quadratic minimum of the difference after substituting the lower bound on m exceeds .000330.

Set \(T=\Sigma^{-1}-.983I,\ t=e^\top Te,\ v=m-.503\). Then \(0\preceq T\preceq.207 I,\ \|\Sigma^{-1}e\|\le.983+1.11t\), so as in V190
\[
 e^\top Ke\ge.983(.503+v-.128x)+(.503-.14208x)t-\sqrt{.207\cdot1.564\,vt}.
\]
Complete in \(\sqrt t\); the coefficient on v is positive. Use \(v\ge.04994x^2\) on \([0,1.41]\), and \(v\ge.305x^2-.503\) on \([1.41,2.204]\) by \(N\preceq .73aM\). The cubic
\[
 (.503-.14208x)\left[.983(.503+v-.128x)-1/2.58\right]-.207\cdot1.564\,v/4
\]
has Bernstein coefficients on these intervals respectively exceeding
\((.05374,.01686,.00551,.000147)\) and \((.00103,.03908,.06953,.07106)\), using endpoint values and derivatives. Hence \(e^\top Ke>1/2.58\), giving the last bound as in V190.