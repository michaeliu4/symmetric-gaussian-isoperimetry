# B111. Far radial scalar tail at low curvature angle

Use V120, T150–151 and R200's trial at a positive T133 paired contact, \(.10\le b\le.15,\ x\le.152\). For \(s\ge4\), the same pointwise scalar test as (200.1) holds with the low-angle price \(.135(x-\chi)^2\), the T150 row for \(W\), the original hinge \(j_F\) of T151, and the same other radial charges. This is only the far tail of the low-angle mixed comparison. It needs no positive support square and no geometric cap on s. The range \(1.70<s<4\) is not covered by it.

Write \(v=bx\le.0228,\ L=2.875\), and \(C_h=s^2-1+v s^3/d_L(sx)\ge0\). The paired integral satisfies \(4(1-Y_\alpha)\ge0\) here. In fact \(P_\alpha(\pm y)\le (1+y)e^{-y}\) by monotonicity of \(-\int_0^y t/(1+\kappa t)\,dt\) in \(\kappa\le1\) for the outward sign and \(\psi(-z)\le\psi(z)\) for the inward sign. Dropping the Gaussian factor in the resulting upper integral gives
\(Y_\alpha\le 2C(2s-b)/(s-b)^2<1\) at \(s\ge4\) by \(C\le.5664\). Also \(f\ge f_L>.49\), so \(2B f_*(f-f_*)\ge0\).

The combined scalar cost \(WG+.135(x-\chi)^2+.003\mathcal D+\mathcal T+.077s(s-L)_+\) plus the support displacement and hinge is at most
\[
 .0107s^3+.080s^2+.11s+.03075 .
\]
Indeed \(V\le.052\) as in B103, \(W G<.115/s\), \(|x-\chi|\le.101\), \(\mathcal D\le (s+1)s^2\), and \(\mathcal T\le.11s\). The support factor has upper bound \(2.4b d(zx-a)\le .6 b x(.93-b/(2x))_+^2<.00331\), where \(d=(.93-z)_+\). The maximum in x uses .152 and the remaining expression decreases in \(b\ge.10\); the small hinge contributes less than \(.15\cdot.352\cdot.152\cdot.534<.00429\). Their sum is below .0077.

Use convexity of \(h^2\) with the negative coefficient \(-C_h\), linearity in P, and
\(f^2=r f_L^2+(1-r)f_H^2-r(1-r)(f_H-f_L)^2\). It suffices to check the two unblended scalar tests, charging the entire \((s^2-1)(f_H-f_L)^2\) to the low side. At \(s\ge4\),
\[
\begin{array}{ll}
 h_H^2<.3595,\quad sP_H<.4489 s^2+.228,\quad f_H=.32+.67s;\\
 h_L^2<.153,\quad sP_L<.180s^2+.1232s,\quad f_L=.57s-.08875 .
\end{array}
\]
For \(P_L\) drop its negative powers and D term, taking its positive \(s^{.155}\) coefficient \(<.308\) after the delay (use the linear lower Taylor bound on \((1.025)^{1+.845}\)). Use \(s^{.155}\le.4s\) for \(s\ge4\). Always \(d_L(sx)\ge.56875\).

After the just displayed costs, the high case is at least
\(.16544s^3-.5824s^2-.3108s+.46645\).
The low case with the additional charge is at least
\[
 (s^2-1)(.1349s^2-.3062s-.5524)-.02095s^3-.08281s^2-.11s-.03075 .
\]
Both polynomials have strictly positive ordinary coefficients about \(s=4\), proving the assertion. This tail margin pays its own R200-style scalar costs only, not any distinct global angular-Jensen/Kato interface.
