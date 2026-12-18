# R134. Exact low-norm chamber of T127

**Scope.** In T127 (127.1), for \(0\le s\le .8,\ 0\le\alpha\le1,\ 0\le b\le .06454\) one has \(\Xi>.000197\). No restriction on an individual curvature ratio is used here. This proves **only** this scalar domain. Crucially the signed endpoint pressure contribution below has denominator \(R^2\), not R. The resulting pressure quadratic need not be positive by itself; a uniform radial remainder pays for it.

### 1. Endpoint and interpolation scales

Write
\[
 R=\sqrt{1+s^2},\quad W=\sqrt2/R,\quad u=s^2/R^2,\quad z=\alpha\sqrt u,\quad
 v=z^2,\quad e=b/R,\quad d=e/2,\quad \xi=zd,\quad \lambda=1.50\sqrt\pi b/2.
\]
Thus \(v<.391,\ \xi\le.0162,\ d\le.0325,\ (1-\lambda)/2>.457\). Integrate in \(dw/\sqrt{2\pi}\); put \(N=e^{-w^2/2}\) and \(G=\psi(zw)^{1/z^2}\), with \(G=N\) at \(z=0\). By \(w=Rt\),
\[
 Y_\alpha(s)/W=\int (1+\lambda\,{\rm sgn}\,w)e^{-ew}N^{1-u}G^u.
\]
Write \(J_z(l)=\int e^{-lw}G,\ S_z(l)=\int({\rm sgn}\,w)e^{-lw}G\) and \(r_0=\sqrt{2/\pi}\). We use the gamma integral and usual Stirling remainder bounds
\[
 J_z(l)=J_z(0)e^{l/z}(1+lz)^{-1-1/z^2},\qquad
 v/12-v^3/360\le\log J_z(0)\le v/12.
\]
Then
\[
 J_z(e)\le 1+.51e^2+.085v-.967ez,\quad
 S_z(e)/r_0\le .669z-.967e.
\]
For the mass, bound the logarithm by \(L-ez+(ez)^2/2,\ L=v/12+e^2/2<.035\); use \(e^L\le1+1.018 L\) and \(\exp(-t+t^2/2)\le1-t+t^2\) at \(t=ez\le.0324\). For the sign, the mode bound \(S_z(0)\le(2/3)r_0 z\) is the two-branch estimate in S98g: if \(p,-q\) are the two preimages of \(L'>0\) under \(a\mapsto a-\log(1+a)\), differentiation gives \(p\ge q/(1-2q/3)\), hence \(d(p-q)/dL'=2+1/p-1/q\le4/3\). Integrate against \(\exp(-L'/z^2)/(z\sqrt{2\pi})\). The sign quotient then follows from
\((1+lz)S_z'(l)=(l-z)S_z(l)-r_0,\ (1+lz)J_z'(l)=(l-z)J_z(l)\):
\(J_z(e)/J_z(0)\le e^{e^2/2}\), and \(J_z(e)/[(1+lz)J_z(l)]\ge [1-z(e-l)]/(1+lz)\ge1-ze\) for \(0\le l\le e\). All formulas extend by continuity at zero.

The interpolation gap satisfies
\[
 (1-u)N+uG-N^{1-u}G^u\ge\frac{u(1-u)}2\frac{(G-N)^2}{D},
 \qquad D=(1-\theta)N+\theta G,\quad \theta=(2-u)/3.
\]
Indeed the gap divided by \(N(G/N-1)^2\) is the positive beta integral with weight \((\sin\pi u/\pi)t^u/(1+t)^3\) times \([1+(G/N-1)/(1+t)]^{-1}\) on \(t>0\), by the fractional-power integral. Its weight has mass \(u(1-u)/2\) and normalized mean \(\theta\) for \((1+t)^{-1}\). Use Jensen and continuity.

### 2. A quadratic test, uniform even at \(\alpha=1\)

We claim
\[
 \frac{1-\lambda}2\int e^{-ew}\frac{(G-N)^2}{D}\ge .325v .
\]
Use Cauchy with \(p(w)=w-.15 z w^2\), numerator \(\int p e^{-dw}(G-N)\), denominator \(\int p^2D\). The sign of p is not assumed. By integrating \((1+zw)G'=-wG\), the moments \(G_j(l)=\int w^j e^{-lw}G\) satisfy
\((1+zl)G_{j+1}=jG_{j-1}+((j+1)z-l)G_j\).
Thus, putting \(J=J_z(d)e^{-d^2/2}\),
\[
 \frac{\int p e^{-dw}(G-N)}{z e^{d^2/2}}
 =\frac{J}{(1+\xi)^2}(.85-.30v+1.30\xi-.15 d^2)
   +.15(1+d^2)-\frac d z\left[\frac J{1+\xi}-1\right].
\]
We have \(1+.082v-1.015\xi\le J\le 1+.085v\): the cubic upper Taylor polynomial of \(\log(1+\xi)\) in the mass identity gives
\(\log J\ge v/12-v^3/360-\xi[1+d^2(1+v)/3]\); for the upper bound use \(\log J\le v/12\).
Accordingly the displayed normalized numerator is at least
\[
 (1+.082v-1.015\xi)(1-2\xi)(.85-.30v+1.30\xi-.00016)+.15-.085\xi>.88 .
\]
This decreases in both variables on \([0,.391]\times[0,.0162]\), by direct differentiation, and exceeds .889 at the far corner. At zero use the limit.

The denominator has normal part \(1+.0675v\) and gamma part at most
\((1+.085v)(1+.5675v-1.215v^2+.54v^3)\).
The latter minus the normal part is at most \(.585v-.98v^2\), by \(v\le.391\). Therefore
\[
 \int p^2D\le1+.0675\cdot.391+\tfrac23(.585)^2/(4\cdot.98)<1.085.
\]
Finally \(.457(.88)^2/1.085>.325\), proving the interpolation claim.

### 3. Pressure absorption, including the radial margin

Combining the above bounds gives
\[
 \begin{split}
 Y_\alpha(s)&\le W+A_0 b^2+B_0 b\alpha +D_0\alpha^2,\\
 A_0&=.51W/R^2-1.45/R^2,\qquad
 B_0=(1.004-.967W)s^3/R^4\le0,\\
 D_0&=W(s^4/R^4)(.085-.325/R^2).
 \end{split}
\]
Indeed the tilt contributes \(W\lambda r_0(.669uz-.967e)\), which prices its negative \(b^2\) contribution at \(-1.50\cdot.967/R^2\). Throughout the stated s range
\[
 .307-4A_0>2.46,\qquad 4W(.325/R^2-.085)/R^4>.185.
\]
Both left sides decrease with R and have endpoint values above 2.4699 and .18586. The T127 pressure multiplier is bounded by
\[
 1.015 s h^2/(1-b\alpha s)+P<1.505
\]
since \(P\) and \(s h^2\) increase (on each linear piece \(h+2s h'>0\)), and \(h(.8)=1.265,\ P(.8)=.13379875\).

For completeness the fixed algebra proving
\[
              (1-s^2)H_* -4(W-1)>.0027
\]
is as follows. Write \(T=s+.0445s^2\). In order on \([0,.2],[.2,.4],[.4,.8]\), the pairs \((h,k)\) are
\[
 (1.389,.311993146),\
 (1.413-.12s,.311993146-.0144(T-.20178)),\
 (1.465-.25s,.2692+(1.0445-T)/16).
\]
Use \(H_*=h^2-.455^2-sk>0\). For \(D(s)=(1+s^2)(3.9973+(1-s^2)H_*)^2-32\), the degrees on the three pieces are 8,12,12. Substitution on each interval \([a,b']\) gives all coefficients of \((1+t)^{\deg D}D((a+b't)/(1+t))\) greater than .5073, .3961 and .00250 respectively by expanding the three polynomials. Explicitly at index k take \(\sum_j[s^j]D\sum_{\ell=0}^k\binom j\ell\binom{\deg D-j}{k-\ell} a^{j-\ell}(b')^\ell\), omitting zero binomial terms. The squared inequality has the stated positive sign.

Writing \(v_0=\alpha s^2\) now yields
\[
 \Xi>.0027+2.46 b^2 + .185v_0^2 -1.505 b v_0
 \ \ge\ .0027+(2.46-1.505^2/.740)(.06454)^2>.000197.
\]
The three one-variable expansions are included in rank-R134.py for replay.
