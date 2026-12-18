# G176. Coupled endpoint normalization and a common two-piece radial barrier

Use R179's T133 hypotheses, \(k\ge26,\ .15\le b\le.20\); the real angular parameter is \(.15\le x\le.38\), independently of the sign of its displacement from the active interval. Write \(F=4(1-Y_x(s))\). This is the **real** angular function, not a nodal interpolation. We prove an explicit lower barrier for F at all \(s\ge0\). It does not include the angular gain \(4(Y_x-Y_\alpha)\) or the support-field comparison.

## 1. Coupling secant height to its tilt

Let \(c=1/\sqrt\pi,\ l=1/\sqrt k,\ t=b-l\). Instead of R179's absolute bound on C, retain the signed tilt error:
\[
 |\gamma-b|\le.0852b^3,\qquad C/c\le1+b^2/6+.01955b^4+c_0 b(\gamma-b),\qquad
 c_0=\begin{cases}.337,&\gamma\ge b,\\ .333,&\gamma<b.\end{cases}
\]
Indeed in R179 §2 the coefficient \(A-1+l^2/6\le.01478l^4\), since \(\log A\le-l^2/6+l^6/45\), \(1/72+.04/45<.01478\). Its \(B-l/3\le.0047l^3\), and the integral minus \(t^2/6\) is at most \(.102t^2\). As \(t\le .413l^3\), \(b^4-l^4\ge4l^3t\), these three contributions total at most \(.01955b^4\). Also
\[
 \frac{m_k(b)-1/2}{cb}\in
 [1/3-.0022(.04),1/3+.04(.0047+(.537-1/3).413)]
 \subset[.333,.337]
\]
by the same derivative bounds. This proves the assertion. Enlarging C decreases F; the resulting lower estimate is concave in \(\gamma\) (the chosen scalar upper bound is convex). Thus it suffices to use **both endpoints**
\[
 e=\pm .0852,\qquad \gamma=b+e b^3,\qquad C/c=1+b^2/6+(.01955+c_0 e)b^4
\]
with the corresponding choice of \(c_0\). No true normalization outside the T133 scope is asserted.

## 2. Fixed barrier and sign check

Set \(X=(x-.15)/.23,\ B=(b-.15)/.05\) in this section. The attached integer tensor G176-data is indexed, in order, by negative/positive e, then Bernstein index in X of degree 5, in B of degree 4, left/right branch, and Bernstein index in t of degree 20. Divide all integers by \(10^{13}\). Denote the resulting polynomial by \(P_e(X,B,t)\) on each branch, where \(t=s\) up to 1, \(t=(s-1)/(s+1)\) from 1. Then
\[
 F(s)\ \ge\ \min_{e=\pm .0852} P_e(X,B,t).
\]
Equivalently any later lower-bound test monotone in F may be checked against both \(P_e\).

For clarity we verify the barrier entirely by integer polynomial inequalities. Each endpoint F has \(F(\infty)=4\) and
\[
 F(0)\ge 4\{1-1.414213563(C/c)(1+b^2/2+b^4/8+.021b^6)
       +(1+e b^2)(b^2+b^4/3+b^6/15)\}.
\]
Use the exponential Taylor bound (the tail after the cubic in \(b^2/2\) is at most the next term divided by \(1-.02/5\)), and the odd signed integral \(\int_0^\infty e^{-r^2/2}\sinh(br)\,dr\ge b+b^3/3+b^5/15\). At both endpoints the difference of the indicated bound and P is positive. The left P has zero derivative at zero. At the join both values agree and \(P'_{\rm right}(0)=2P'_{\rm left}(1)\) in their own t variables, by direct equality of tensor entries and first differences.

Use R176 §2's exact real-angle operator
\[
 \mathcal L f=-x^2(s^2 f'/p)' +[p/s+xb(s^2-1)/p]f'+(1+bR_*)f,
 \quad p=1+s^2,\ R_*=b/p+2xs/p^2 .
\]
Its equation \(\mathcal L F=4(1-e b^3R_*)\) holds at each artificial endpoint independently of C. The difference from \(\mathcal L P_e\), multiplied by \(p^2\) on the left or \((1+t)((1+t)^2+(1-t)^2)^2\) on the right, is strictly positive. Here are the ordinary tensor Bernstein lower bounds in \(X,B,t\), using successive quarters in X, the full interval in B and successive sixteenths in t:
\[
\begin{array}{rr|ccc}
 e &\text{piece}&\text{degrees of residual}&\text{endpoint gap}&\text{residual}\\
 -& L&(7,6,24)&9.997\,10^{-7}&9.890\,10^{-7}\\
 -& R&(7,6,27)&9.999\,10^{-7}&3.550\,10^{-6}\\
 +& L&(7,6,24)&9.999\,10^{-7}&9.890\,10^{-7}\\
 +& R&(7,6,27)&9.999\,10^{-7}&3.550\,10^{-6}
\end{array}
\]
For the endpoint gaps use collected degrees. The coefficient of index h for a degree-n expansion of \(t^i\) on \([a,d]\) is \(\sum_{j\le\min(i,h)}\binom ij a^{i-j}(d-a)^j\binom hj/\binom nj\), independently for each variable. The R176 maximum principle (either one-sided second derivative at the join) proves the claim.

The G176-replay and G176-output companions reproduce these signs, using G176-data as JSON. G176-design uses approximate collocation only to propose the rational coefficients. That procedure is **not** used to certify the inequalities; signs are checked at the fixed integer values.