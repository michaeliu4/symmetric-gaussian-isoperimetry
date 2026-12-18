# R140. Uniform dilation ascent in surface dimensions d≤12; conditional fixed-knot application

Write \(n=d+1\). For an origin-symmetric finite-Gaussian-area stationary chamber with \(H-u=b\), \(u=x\cdot\nu\), \(0<b\le.35\), let \(E\) be normalized Gaussian surface expectation. Assume the radial stationarity identity
\[
 E[(d-t-bu)F(t)+2(t-u^2)F'(t)]=0,\qquad t=|x|^2,
\]
and finite Gaussian moments through \(Et^2\), valid for the minimizing boundaries under T31–32's regularity and cutoff assumptions. No covariance sign, mean-support sign or convexity assumption is used. For \(h\ge0\) put
\[
 L(h)=\log\big((1+h)^{d/2}E e^{-ht/2}\big).
\]
This is the log perimeter ratio for the dilation by \(\sqrt{1+h}\). If \(d\le12\), then
\[
 \boxed{\quad \frac{4L(H_0)}{b^2}
 \le \frac{1-(12-d)Y/48+5\epsilon/6+10\epsilon^2}{1+\epsilon}<1 ,
 \quad Y=\frac{H_0}{1+H_0},\quad \epsilon=b^2/8 \quad}                         \tag{140.1}
\]
for **every** \(H_0>0\). The improvement over T32 is to design the integrating factor and the covariance correction jointly so that no separate radial variance bound is needed.

## 1. Exact drift correction

Use \(E_h\) for expectation tilted by \(e^{-ht/2}\), \(U_h=E_h u\). Then
\[
 L'=\frac{E_h(bu-hu^2)}{2(1+h)},\quad
 U_h'=-\tfrac12\operatorname{Cov}_h(u,t),\quad
 L''=-\frac d{2(1+h)^2}+\tfrac14\operatorname{Var}_h(t).
\]
For any smooth \(g>0\), \(r\) vanishing at \(0,H_0\), subtract \(b(rU_h)'/2\) from \(gL'\). Inside \(E_h/[2(1+h)]\) the resulting expression is
\[
 bu\left[g-(1+h)r'+(1+h)r(t-E_ht)/2\right]-ghu^2 .
\]
Maximize the quadratic over u and integrate:
\[
 \frac4{b^2}\int_0^{H_0} gL'\,dh
 \le\int_0^{H_0}\frac{[g-(1+h)r']^2+(1+h)^2r^2\operatorname{Var}_h(t)/4}{2h(1+h)g}\,dh.
\]
Choose \(a=(1+\epsilon)^{-1/2}\), \(y=h/(1+h)\),
\[
 R=a y(1-y/Y),\qquad W=R^2/y,\qquad g=1-\epsilon\,dW/dh,\qquad r=R\sqrt g .
\]
At \(h=0\) use continuous extension; \(g>0\) below. Note \(r'(0)=a^2=g(0)\), so there is no logarithmic divergence. The \(L''\) term on the right is \(W L''/2\), integrating by parts to \(-W'L'/2\), exactly the correction from g on the left. Changing to y gives
\[
 \frac{4L(H_0)}{b^2}\le
 \int_0^Y\frac{[\sqrt g-(1-y)(R_y+Rg_y/(2g))]^2+(d/2)R^2}{2y}\,dy.      \tag{140.2}
\]

## 2. Elementary polynomial estimate

Set \(z=y/Y,\ c=(1-Yz)z(1-z)\) and
\[
 F=1-(1-Yz)^2(1-z)(1-3z),\quad g=a^2(1+\epsilon F),\quad
 J_0=z[2+Y(1-2z)],\quad K=F-c F_z .
\]
Then \(0\le F\le4/3,\ -8/3\le F_z\le6,\ 0\le F\le6z,\ |K|\le9z\), using \(-1/3\le(1-z)(1-3z)\le1\). The square bracket in (140.2) divided by a is
\[
 J=J_0+\sqrt{1+\epsilon F}-1-\epsilon c F_z/[2(1+\epsilon F)].
\]
Consequently \(0\le(1-3\epsilon)z\le J\le J_0+\epsilon K/2+4\epsilon^2 z\). The upper error follows from \(F(F_z)_+\le8\). Direct integration gives
\[
 \int_0^1\frac{J_0^2+(d/2)Y^2 z^2(1-z)^2}{2z}\,dz=1-Y/3+(d+4)Y^2/48,
\qquad
 \int_0^1\frac{J_0 K}{2z}\,dz=\frac{Y^4-7Y^3+35Y^2-70Y+350}{420}\le5/6.
\]
The extra second-order terms after squaring the upper bound on J contribute at most \(\epsilon^2[4\int_0^1 J_0\,dz+(4.5+4\epsilon)^2/4]\le10\epsilon^2\), since \(\int J_0=1-Y/6\). This proves (140.1) because \(10\epsilon<1/6\).

## 3. Application and limitations

At the rank-nine/ten crossing \(m=\tau_{9,10}\) in ambient rank ten write \(P=I_{10}(m)\), \(J=j_9(m)=j_{10}(m)\). The elementary crossing brackets are
\[
 .5649667138<m<.5649667141,\quad
 3.004048765<R_9<3.004048767,\quad
 .34097614<b_9<.34097617,\quad
 .55309889<J<.55309891,\quad .56942285<C_{10}<.56942288,
\]
with \(R_i=F_i^{-1}(m),\ b_i=R_i-(i-1)/R_i,\ C_{10}=\rho_{10}(3)\). In particular \(J e^{b_9^2/4}<C_{10}\). A reproducible elementary check is to use \(F_i(r)=c_i\sum_{k=0}^{100}(-1)^kr^{i+2k}/[(i+2k)2^k k!]\) with the first omitted term as error, \(c_i=2^{1-i/2}/\Gamma(i/2)\), on \(3\le r\le3.18\), and the corresponding exponential series for densities. At each displayed mass endpoint one can compare density differences by bisection for each radius to width \(10^{-16}\); the rank-nine minus rank-ten density differences respectively lie in \((6.58,6.60)10^{-13}\) and \((-1.157,-1.155)10^{-12}\). Use e.g. \(3.14159265358979323846264338327950288<\pi<3.14159265358979323846264338327950289\).

Suppose \(P\le J\), and orient the smaller side \(\Omega\) by \(H-u=b\), \(0<b\le b_9\) as at a putative B058 maximizing knot. This bound also holds for exact equality if the two neighboring phase arcs are already known for this ambient profile. T31's inward parallel sweep to the empty set has maximal cost P. If the origin is interior to \(\Omega\), dilation to infinity converges in Gaussian \(L^1\) to the whole space. By (140.1) the concatenated even sweep has maximal cost \(<C_{10}\), contrary to T40.

If the origin lies on the boundary, a blow-up subsequence instead converges in Gaussian \(L^1\) to a stationary perimeter-minimizing (among even competitors) cone at the origin, with Gaussian perimeter at most \(P e^{b^2/4}\) by lower semicontinuity. Here one needs the usual blow-up and regularity inputs for the particular minimizer at the origin; equivalently it suffices to know that one such tangent is a nontrivial stationary cone admitting T31's two normal sweeps. For a cone minimizing among even competitors, away from the vertex one has ordinary local minimizing properties by varying antipodal disjoint balls simultaneously, hence regularity and the standard singular nearest-ball exclusion there. At the vertex a nearest ball on either side would give a whole open halfspace on that side by homogeneity; central symmetry would make that side full measure, impossible for a nontrivial tangent. The cone can be expanded to full by its outward sweep with nonincreasing upper cost (zero pressure). For the connection to the cone use the fixed-limit sublevel interpolation in S18: it only costs arbitrarily small additive error. One does not require uniqueness of tangent. This conditional step is separate from the smooth/radial estimate (140.1).

Consequently in this pressure range **an adverse smaller-side chamber containing the origin is impossible**. This does not on its own exclude the case where the origin is exterior to the smaller side, or a favorable convex larger-side chamber. In particular \(E u>0\) alone does not justify sweeping a dilation to the full set.


**Internal check.** The coordinator independently derived the covariance cancellation, checked the \(\epsilon\)-polynomial upper estimate, and replayed the rank-nine/ten crossing, pressure and strict width margin using directed fixed-point intervals. The conservative margin using the directed \(J,b_9\) bounds is \(>1.1554\cdot10^{-5}\). The interior-origin subcase uses the established T31/T40 width inputs. The boundary-origin subcase keeps the tangent/cone hypotheses explicit; there is no all-chamber exclusion.

