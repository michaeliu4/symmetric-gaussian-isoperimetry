# R196. Quantitative discrete angular chord by truncating the one-low resolvent

Use only R193's parameter assumptions and angular notation. For \(1/2\le x\le 1/\sqrt2\) use either bracketing pair \(a=1/\sqrt j,\ \ell=1/\sqrt{j+1},\ j=2,3\). Overlines denote linear interpolation in x at those endpoint nodes, not the real-rank surrogate. Then
\[
 \boxed{4(\overline Y-Y_\alpha)\ge .100\,{\cal B}_{.30}(s) G\quad (s>0).}
\]
This proves a scalar angular margin, not a spatial test. The mechanism is analytic: monotonicity of a truncated resolvent and a differential comparison of two extremal functions. All moment cuts below are rational elementary checks; there is no angular or spectral case grid.

## 1. A truncation valid for any rank j

Let \(P(z)=\prod_i\psi(-z\alpha_i)\), with positive z inward. Let the extremal shape be j copies A, one B,
\(jA^2+B^2=1,\ jA^3+B^3=x,\ 0\le B\le A\).
Write \(P_*,V_*\) for its product and variance, and \(p=\max\alpha_i\). By T137, \(P\le P_*\le\overline P\) for **every** signed z. The actual number of coordinates is sufficient by the moment constraints, ignoring a zero low slot. At the endpoints take limits for the extremal functions. The old chord will only be used outside the two windows below.

For \(w_i=\alpha_i^2,\ D_i=(\alpha_i-A)(\alpha_i-B)\), we have
\[
 V-V_*=\sum w_iD_i\ \ge\ \sum_{\alpha_i>B} w_iD_i\ \ge 0 .          \tag{196.1}
\]
To prove the latter inequality, minimize that continuous truncated sum at fixed x in the finite coordinate simplex. Write S for mass \(\sum_{\alpha_i\le B}w_i\). If there are at most j high coordinates, their conditional mean angle is at least A. Indeed if \(S\le B^2\), apply the power means inequality \(\sum_{\alpha_i>B}\alpha_i^3/(1-S)\ge\sqrt{(1-S)/j}\); if \(S\ge B^2\) use \((x-BS)/(1-S)\ge A\). Then Jensen for the quadratic proves the assertion (empty high list is immediate).

Otherwise keep all low coordinates fixed. The high entries at the minimum locally minimize their sum of fourth powers at given second and third powers, strictly inside the constraints \(\alpha_i>B\). They are either all equal or copies of a larger value and a **single** smaller value: Lagrange multipliers give a quadratic of positive leading coefficient after division by the coordinate, and repeating the smaller root gives a negative constrained second variation by taking opposite velocities on those entries. In the nonequal case the two constraints have independent gradients. Rescale the high entries by \(1/\sqrt{1-S}\). Their angle is \(\ge(x-BS)/(1-S)^{3/2}\ge x\). With at least \(j+1\) entries the equal case is impossible, except at \(\ell=x\) and equality where the smaller or equal coordinate would be \(\le B\). The one-low case must have exactly j large entries since with more its angle is strictly below \(\ell\). But the low entry after normalization is then at most B (the angle decreases with the low entry), again impossible. This proves (196.1).

For \(0<z<1/A\), working where \(P(z)>0\), take \(f(y)=(1-zvy)^{-1}\) for \(0\le v\le1\). On the high entries \(D_i f(\alpha_i)\ge D_i f(A)\), and on the rest \(D_i\ge0,\ f\ge1\). Thus \(\sum w_i D_i f(\alpha_i)\ge V-V_*\). Subtracting the linear interpolant of f at A and B, then using R162's log integral and Jensen in \(4v^3dv\), gives
\[
 \log(P_*/P)=z^4\int_0^1\frac{v^3\sum w_i D_i f(\alpha_i)}{(1-zvA)(1-zvB)}\,dv
 \ \ge\ \frac{z^4(V-V_*)}{4(1-.8zA)(1-.8zB)} .                   \tag{196.2}
\]
At \(A=B\) use the tangent interpolant. A vanishing actual product needs no logarithm.

For negative z write \(y=-z\). A companion bound valid at every outward distance is
\[
 \log(P_*/P)\ \ge\ y^4(V-V_*)/[4(1+ya^{1/3})^3].                  \tag{196.3}
\]
Indeed maximize \(\log P+cV\) at fixed x with \(0<c<y^4/[4(1+ya^{1/3})^3]\). The multiplier equation after dividing by a positive entry t is \(-y^2/(1+yt)+4ct^2-c_1-c_2t=0\), strictly concave throughout \(0<t\le a^{1/3}\) since every spectrum has \(p\le x^{1/3}\). Thus the T137 argument again gives the one-low or equal optimizer (repeated smaller root has positive constrained second variation). Pass to the limiting c.

## 2. A quotient for the extremal shape

Here restrict to \(j=2,3\), let \(r=B/A,\ h=1-zA,\ R=1-zB\), and take \(-3\le z\le1.30,\ z\ne0\). All extremal factors are positive. On the open angle interval \(V_*'=\frac43(A+B)-2x,\ V_*''=\frac49(1/(jA)-1/B)/(A-B)-2<0\). By T137's exact product derivative formula
\[
 \frac{P_*''}{-z^4V_*''}=
 \frac{P_*}{h^2R^2}
 \frac{(j-1)r(1-r)+(j-r^2-2jr(1-r))h+jr(1-r)h^2}
 {4(j-r)+18jr(1-r)/(j+r^2)}
 \ \ge\ c_j\frac{P_*}{hR^2},
 \quad c_2=.145,\ c_3=.17 .
\]
Indeed the numerator divided by h is at least \(j-r-r(1-r)(\sqrt j-\sqrt{j-1})^2\) by AM–GM. Replacing the squared coefficient by .172 or .102 and clearing \(j+r^2\), the desired polynomial in \(w=r-1/2\) is respectively
\[
 .01575-.358w+5.774w^2-.248w^3+.172w^4,\qquad
 .222125-.2655w+9.966w^2-.218w^3+.102w^4,
\]
both positive by \(|w|\le1/2\) and the quadratic discriminant.

For \(0\le z\le1.30\), set \(d_2=.60,\ d_3=.49\). Then \(hR^2\le hR\le1-d_j z\): indeed \(A+B-zAB\ge A+.08B\) has the required bound by checking endpoints of \((1+.08r)/\sqrt{j+r^2}\). Also \(P_*\ge(1-az)^j e^{z/a}\) by monotonicity in x. Therefore \(P_*+z^4V_* c_j(1-az)^j e^{z/a}/(1-d_jz)\) is convex in x, hence below the chord of P (at both endpoints \(V_*=0\)). To add the remaining \(V-V_*\), use (196.2) and \(1-e^{-q}\ge q/(1+q)\). Indeed \(V\le x^{4/3}-x^2\le4/27\), and
\[
 c_j[4(1-.8zA)(1-.8zB)+4z^4/27]\le c_j[4(1-.8za)+4z^4/27]\le1-d_jz.
\]
The first inequality uses \(a-A=B^2/[j(a+A)]\le.225 B\), \(1-.8zA>.26\); the second follows by endpoint comparison of a convex polynomial. Thus
\[
 \overline P(z)-P(z)\ge c_j z^4 V\,(1-az)^j e^{z/a}/(1-d_jz).       \tag{196.4}
\]

For \(0\le y=-z\le3\), \(hR^2\le(1+.708y)^3,\ P_*\ge e^{-y^2/2}\). The same argument via (196.3), now using \(a^{1/3}<.891\), gives
\[
 \overline P(-y)-P(-y)\ge .145 y^4 V\,e^{-y^2/2}/(1+.72y)^3.          \tag{196.5}
\]
Here \((1+.72y)^3-.145[4(1+.891y)^3+4y^4/27]\ge.42+.609y+.173y^2-.038y^3-.022y^4>0\) by \(y\le3\).

## 3. Integrating the two windows

As in R193 write \(u=1/s,\ \tau=2/(1+u^2),\ v=1-u^2\). In the following estimates divide by \(G{\cal B}_{.30}\). The inward sign has coefficient \(C-\gamma/2>.489\) before the favorable \(e^{buz}\). At \(s=1\) the resulting lower bound from (196.4) is \(M_0\) where
\[
 M_i=4\cdot .489 c_j\int_0^{1.30} (z^2/2)^i z^4 e^{-z^2/2+z/a}(1-az)^j(1-d_jz)^{-1}dz .
\]
For \(j=2,3\) respectively, \((M_0,M_1)>(.08269,.04016),(.10110,.05200)\) componentwise. To check by hand, lower \(1/a\) in the exponential to \(1.41421,1.73205\) respectively, increase a in the power to \(.70711,.57736\), truncate the exponential in its nonnegative argument through order 12, and expand the geometric denominator through power 40; integrate the polynomial. For \(s\ge1\) the extra factor is \(e^{v(z^2/2-.30)}\), so Jensen with these moments retains at least .08269 (equivalently use the tangent at zero and substitute the two lower bounds). For \(s\le1,\ \tau\ge.5\), the extra factor is \(\tau^{-5/2} e^{-(1/\tau-1)z^2}\ge1\) by checking both endpoints in the concave log as a function of \(1/\tau\).

If \(\tau\le.5\) the inward contribution alone suffices: substitute \(z=\sqrt\tau\,w\) and keep \(w\le1.55\), so \(z<1.1\). On that interval
\[
 (1-az)^j e^{z/a+z^2/2}/(1-d_jz)\ge1.
\]
The log derivative has the sign of \(d_j(1-az)-az^2(1-d_jz)\), decreasing since \(3d_j z<2\), and both endpoints pass (at 1.1 the ratios exceed 1.25). Thus the contribution is at least \(4\cdot.489\cdot.145\int_0^{1.55}w^4 e^{-w^2}dw>.105\).

For all s the outward contribution is at least .0196. If \(s\le1\) put \(y=\sqrt\tau\,w\); otherwise use \(y=w\). Retain \(0\le w\le3\). By (196.5) the normalized lower bound is
\[
 4\cdot.145\cdot.564 (1+.884b)\int_0^3 w^4e^{-w^2}
 \frac{e^{-\sqrt2 b w+v_+(w^2/2-.30)}}{(1+.72w)^3}\,dw .
\]
Indeed \(C+\gamma/2\ge.564(1+.884b)\). The measure has mass \(>.662\), normalized mean w below 1.506 and mean \(w^2/2>1\) (Taylor 64,65 in \(-w^2\), likewise order 25 below at 1.55). Jensen on the exponential and convex negative log therefore gives at least \(4\cdot.145\cdot.564\cdot.662(1+.884b)e^{-\sqrt2 b\cdot1.506}/(1+.72\cdot1.506)^3>.0196\) by substituting \(b=.15\). Adding the estimates proves the claim.