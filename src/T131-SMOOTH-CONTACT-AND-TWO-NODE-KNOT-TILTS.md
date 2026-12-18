# T131. Continuous χ tangent at a smooth maximum, two-node secant at a knot

**Scope.** This proves an equality-preserving scalar organization of the remaining paired-tube comparison, not that comparison. It uses the actual dimension-free aperture \(0<b\le .38\) and the rank-8-and-up window from T129, R6. No continuous-rank minimum may be substituted for the discrete target at knots.

## A. Curvature parametrization

Fix \(0\le b\le.38\). Let \(x>0,\ d=(1-bx)/x^2\ge1,\ k=d+1,\ R=1/x\), with d real. Then the pressure radius obeys \(R-d/R=b\). Write \(m(x)=F_k(R)\), \(P(x)=\rho_k(R)\), \(Y(x)=1/P(x)\) and \(D(x)=(1-m(x))/P(x)\) for the normalized χ law in rank k. Use \(x_j=2/(\sqrt{4(j-1)+b^2}+b)\) for integer rank j. For \(C\ge\gamma/2,\ \gamma\ge0\) the signed tube value on the pressure sphere is
\[
 \begin{split}
 T(x)&=\int_{\mathbb R}(C+\tfrac{\gamma}2\operatorname{sgn}t)
 e^{-bt-t^2/2}\psi(xt)^d\,dt\\
 &=(C-\gamma/2)Y(x)+\gamma D(x)
 =\frac{C-\gamma(m(x)-1/2)}{P(x)},\qquad
 \psi(z)=(1+z)_+e^{-z}.
 \end{split}                                                       \tag{131.1}
\]
Indeed the law of \(R+t\) over \(t>-R\) is precisely the integrand without the weight, multiplied by \(P(x)\). We prove the following tangent geometry:

* \(D'>0,\ D''<0\) throughout.
* \(Y''<0\) for \(d\ge3\); whenever \(1\le d\le3\), its derivative is strictly smaller than every derivative at \(d_*\ge7\).
* \(Y'<0\) at every \(d\ge7,\ b\le3x\).

It follows that any such T with positive coefficients is strictly below each supporting tangent based at \(d_*\ge7\), also against the outer ranks \(1\le d<3\). In the second bullet the derivative bound applies to every point of the stated intervals, independently of coefficient choices.

## B. The exterior Mills integral is strictly concave in x

For \(t\ge0\), \(D=\int_0^\infty e^{-\Psi}dt\), with
\[
 \Psi=t^2/2+bt+(1-bx)t^2\int_0^1\frac{y}{1+xty}dy.
\]
Differentiation gives
\[
 g=-\Psi_x=t^2\int_0^1\frac{y(b+ty)}{(1+xty)^2}dy,\qquad
 h=\Psi_{xx}=2t^3\int_0^1\frac{y^2(b+ty)}{(1+xty)^3}dy.
\]
Both are strictly positive away from zero; polynomial bounds against the Gaussian justify differentiation. With \(\langle\cdot\rangle=\int_0^\infty(\cdot)e^{-\Psi}dt\), Cauchy yields
\[
 2g^2\le h t\int_0^1\frac{b+ty}{1+xty}dy
       \le h(t\Psi_t/4+3bt/4).
\]
For the last step write the integrand as \(b+(1-bx)ty/(1+xty)\), and use
\(4\int_0^1 y/(1+vy)\,dy\le1+1/(1+v)\) by bounding the reciprocal by its chord; \(\Psi_t=t+b+(1-bx)t/(1+xt)\). Since \(t h_t\le4h\), integration by parts gives \(\langle t^2 h\rangle\le\langle t\Psi_t h\rangle\le5\langle h\rangle\), hence \(\langle t h\rangle\le\sqrt5\langle h\rangle\). Thus
\[
 D'=\langle g\rangle>0,\qquad
 2\langle g^2\rangle\le (5/4+3b\sqrt5/4)\langle h\rangle<2\langle h\rangle .
\]
In particular \(D''=\langle g^2-h\rangle<0\).

## C. The total integral

Put \(z=bx\). Directly from the χ normalization
\[
 \log(Y/\sqrt\pi)=J(d)+L(x),\qquad
 J(d)=\log\Gamma((d+1)/2)-\tfrac d2\log(d/2)+\tfrac d2-\tfrac12\log(2\pi),
\]
\[
 L=\tfrac d2\log(1-bx)+\frac b{2x}
   =\sum_{j\ge0}\frac{b^{j+2} x^j}{2(j+1)(j+2)}.
\]
In particular \(0\le L\le b^2/[4(1-z)]\), \(0\le L'\le b^3/[12(1-z)]\) and \(0\le L''\le b^4/[2(1-z)]\). The digamma integral reads
\[
 J'(d)=\tfrac12\int_0^\infty e^{-dt}A(t)\,dt,\quad
 A(t)=1/t-1/\sinh t .
\]
For example, subtract the log integral from Euler's digamma series, pairing each constant reciprocal at \(d/2+j+1/2\) with the integral of \(1/(d/2+u)\) over \([j,j+1]\). Their Laplace difference has a nonnegative kernel by midpoint convexity; summing and rescaling gives the display. Power series for \(\sinh\) give
\[
 \frac t{6+t^2}\le A(t)\le t/6,\qquad A(t)\ge t/6-7t^3/360 .
\]
The lower rational bound uses \(\sinh t\ge t+t^3/6\), the upper bound uses \((1-t^2/6)\sinh t\le t\), and for the second lower bound the coefficients of \((1-t^2/6+7t^4/360)\sinh t-t\) are nonnegative. Jensen on the probability density \(d^2t e^{-dt}\), with second moment \(6/d^2\), gives
\[
 \frac1{12(d^2+1)}\le J'(d)\le\frac1{12 d^2},
 \qquad J''(d)\le-\frac1{6d^3}+\frac7{30d^5}.
\]
Thus \(-1/(12d)\le J(d)<0\) by the Stirling limit. Consequently
\[
 \frac{x(2-z)}{12[(1-z)^2+x^4]}\le-\partial_x J
 \le\frac{x(2-z)}{12(1-z)^2},
\quad
 \partial_{xx}J\le-\frac{1-7(2-z)^2/(5d^2)}{6(1-z)^3}.
\]
When \(d\ge3\), \(x<.578,\ z<.22\). Then \(\partial_{xx}J<-.062,\ L''<.014,\ |(\log Y)'|<.159\), proving \(Y''<0\). At \(d\ge7,\ b\le3x\), \(x<.378,\ z<.144\), so \(-\partial_x J>.15 x\) and \(L'<.043 x\); hence \(Y'<0\).

For \(1\le d\le3\), \(.517\le x\le1\). In this range
\[
 -\partial_xJ\ge .08+.04 b .
\]
Indeed \(x(2-bx)-(.96+.48 b)[(1-bx)^2+x^4]\) is concave in x; at 1 it equals \(.08-.04 b-.48 b^3>0\), and at .517 it has constant \(>.005\), linear coefficient \(>.20\), nonnegative quadratic coefficient and cubic coefficient \(>-.13\). Since \(L'\le b^3/[12(1-b)]<.020 b\) for b positive and vanishes at zero, and \(Y/\sqrt\pi\ge e^{-1/12}>.92\), we obtain
\[
 Y'/\sqrt\pi\le-.92(.08+.020 b).
\]
On the other hand at every \(d_*\ge7\) one has \(Y/\sqrt\pi<1.044\), \(x_*\le.378/(1+.189 b)\), and
\[
 Y'(x_*)/\sqrt\pi\ge-1.044\cdot\frac{.063}{(1-.189 b)^2}.
\]
For the latter use the increasing upper estimate for \(-\partial_x J\) at that x bound. The last lower bound strictly exceeds the previous upper bound by checking \(b=0,.38\) and convexity of \((1-.189 b)^{-2}\). This proves all three bullets.

## D. Application to the maximum-gap alternative

Let \(J_{\rm cyl}(m)=\inf_{j\in\mathbb N} j_j(m)\) on the larger side. Suppose a positive maximum of \(J_{\rm cyl}-I_\infty\) occurs at \(m_0\in(1/2,1/2+D_{\rm end})\), \(D_{\rm end}=\tau_{78}-1/2\), and let b be the pressure of any actual minimizing core there, as in T129. In a smooth active arc k≥8 the left and right slopes force \(b=b_k(m_0)\), so \(m(x_k)=m_0\). At a knot of k and k+1,
\(b_{k+1}(m_0)\le b\le b_k(m_0)\),
thus \(m(x_k)\le m_0\le m(x_{k+1})\).

In both cases \(b\le3x_k\), also \(b\le3x_{k+1}\) at a knot. Here is an explicit justification from R6: \(m_0\le\tau_{k-1,k}<1/2+.41/\sqrt{\pi(k-1)}\) from the \(\theta\) upper bound \(A u W+.31u^3\) at \(u=1/\sqrt{k-1}\), with \(A\le1,\ W\le1/3+(8/135)u^2\). But \(F_k(\sqrt{k+1})\) exceeds this upper bound. Indeed the R6 baseline at \(\sqrt k\) exceeds \(1/2+.95/(3\sqrt{\pi k})\); the additional interval contributes at least \(.75/(2\sqrt{\pi(k+1)})\) by the χ log-density derivative \((k-1)/r-r\ge-2/\sqrt{k+1}\) there and baseline height \(>.95/\sqrt\pi\). Thus \(R_k(m_0)^2<k+1\) and \(b\le b_k(m_0)\le 2/R_k(m_0)\le2x_k\). Also \(x_k/x_{k+1}\le\sqrt{k/(k-1)}\), giving the desired bounds.

**Smooth arc.** Set
\[
 a=\frac{1}{Y(x_k)-Y'(x_k)D(x_k)/D'(x_k)},\qquad
 \gamma=-a\,Y'(x_k)/D'(x_k),\qquad C=a+\gamma/2.
\]
These are positive. Then \(T(x_k)=1,\ T'(x_k)=0\), and \(T(x)<1\) at every other real node. Also \(C-\gamma(m_0-1/2)=j_k(m_0)\). The angular tilt is equivalently \(\gamma=-P'(x_k)/m'(x_k)\): since \(m=1-D/Y\), its derivative is negative at this point.

**Knot.** Solve
\[
 aY(x_i)+\gamma D(x_i)=1,\qquad i=k,k+1,\qquad C=a+\gamma/2.
\]
Both coefficients \(a,\gamma\) are positive because D is strictly increasing and Y strictly decreasing between the two nodes, by §C. Strict concavity there and the derivative bounds elsewhere give \(T<1\) at every other integer-rank node. On the other hand, writing \(m_i=m(x_i)\), the two equations say \(C-\gamma(m_i-1/2)=P(x_i)=j_i(m_i)\). Since \(j_i\) is strictly concave with derivative \(-b\) at \(m_i\),
\[
 j_i(m_i)\ \ge\ J_{\rm cyl}(m_0)+b(m_0-m_i)
\]
with strict sign unless \(m_i=m_0\). Interpolating with the nonnegative weights making the weighted mean of the two \(m_i\)'s equal \(m_0\) gives
\[
 C-\gamma(m_0-1/2)\ge J_{\rm cyl}(m_0),
\]
strict if the actual b is strictly between the endpoint pressures. The interval *between* the integer nodes has \(T>1\); no continuous-rank replacement is justified at a knot.

In either case the missing step is to prove for the actual chamber with the chosen weights
\[
 E\int_{\mathbb R}(C+\tfrac{\gamma}2\operatorname{sgn}t)
 e^{-bt-t^2/2}\prod_i\psi(\kappa_i t)\,dt\le1.
\]
Indeed then the nearest-foot argument would give \(P_{\rm Gauss}\ge C-\gamma(m_0-1/2)\ge J_{\rm cyl}(m_0)\). R120's discrete interpolation can transfer a scalar bound that is affine in the relevant normalized cubic coordinate, but the actual radial norms need not equal the pressure-sphere values. This is not a classification of stationary chambers or a proof for that gap.

**Internal check.** The coordinator verified the Mills integral concavity calculation, the response of the pressure density to continuous rank, the ordered-crossing pressure aperture using the rank manuscript, and both positive-weight matching constructions. The all-shape signed tube inequality after this matching remains open; in particular the secant does not bound real ranks between its two nodes by one.
