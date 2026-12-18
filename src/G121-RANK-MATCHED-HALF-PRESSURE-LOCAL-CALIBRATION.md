# G121. Exact rank-matched half-pressure calibration

**Scope.** Work in the smooth compact convex essential factor of an ordinary fixed-ambient half minimizer, in T124 notation and assuming T129 (the extension of T124–126 to ordinary minimizers via concavity). Write \(n=d+1,\ d\ge78,\ 0<b\le .06454,\ H=u-b,\ s=|A|,\ q=s^2,\ U=Eu,\ \zeta=E\operatorname{tr}A^3\). There is no use of padding or of a dimension-free half minimizer. The following is a **reduction** with a locally sharp scalar inequality, not a claim of a global scalar sign.

### A sphere-exact T126

We can remove the \(1.015\) factor on the non-gradient term of T126 at the price of a localized high-curvature error. For any Lipschitz test \(h=h(s)\) obeying \(h^2\le2(1-b\min(s,4))\),
\[
 E(1-s^2)h^2 \le E(1+.089s)h'^2|\nabla s|^2+
 b E h^2\sum_i\frac{\kappa_i^3}{1-b\min(\kappa_i,4)}
 +2.8 b E s(s-4)_+ .                                               \tag{121.1}
\]
Indeed first improve T126's bound for \(\zeta\) slightly. The bracket
\(1.329 bx+(1-\sqrt{bp})/2,\ x=X/(b\zeta)<1.241,\ p=x+\sqrt x\)
exceeds .375: use \(p\le.85,1.375,1.85,2.356\) on the intervals with cuts \(x=.3,.6,.9\), replacing \(x\) by the respective left endpoint in the positive term. The resulting quadratics in \(\sqrt b\) are decreasing up to \(\sqrt{.06454}\), with endpoint values \(>.382,.376,.378,.382\), respectively. Thus \(\zeta<3.093\cdot.06454/.375<.533\). With \(D=(2+X-6b)/(1-3b)^2<2.55\) by \(X<9.60 b^2\), T126 gives
\[
 J\le J_0+J_\nabla+\epsilon J,\qquad 
 J_0=E h^2\sum_i\frac{\kappa_i^3}{1-b\min(\kappa_i,4)},\quad
 J_\nabla=E\sum_i\frac{\kappa_i|\nabla_i h|^2}{1-b\min(\kappa_i,4)},\quad
 \epsilon=D E s(s-4)_+<.01448 .
\]
Hence \(J\le J_0+1.015 J_\nabla+1.015\epsilon J_0\), where \(1.015D J_0\le 1.015\cdot2.55\cdot2\zeta<2.8\). This proves (121.1), with Lipschitz corners handled as in T127.

### Matching a prescribed rank

Put
\[
 a=d^{-1/2},\quad R=R_d(b)=b/2+\sqrt{d+b^2/4},\quad 
 r_*=\operatorname{med}\chi_n,\quad p_*=\rho_n(r_*),\quad 
 b_*=r_*-d/r_*,\quad s_*=\sqrt d/r_*,\quad \ell=2b-b_*.
\]
Here \(\rho_n\) is the chi density. For (121.2) assume \(s_*\in[.997,1]\), \(0<b_*\le.065,\ p_* >.5\); the elementary median and density bounds or direct brackets of these scalars suffice. In particular \(p_*\pm\ell/2>0\), although \(\ell\) can be negative.

Take T127's \(h\) slopes with the knot \(1\) moved to \(s_*\), value \(h(s_*)=h_*=1.215\) and the slope on \((.4,s_*)\) changed to \(-.265\). Thus the right endpoints and slopes are
\[
\begin{array}{c|rrrrrrrrrrr}
  &.2&.4&s_*&1.03&1.65&2&2.5&3&4&5&\infty\\
 h' &0&-.12&-.265&-.8&-.4&-.3&-.2&-.14&-.10&-.06&0 .
\end{array}
\]
Put \(c=.455,\ \mu=.35,\ f=c+\mu s,\ f_*=f(s_*)\),
\(k_*=(h_*^2-c^2-1)/s_*,\ k'=-(1+.089s)(h')^2,\ k(s_*)=k_*,\ P=\mu^2s+2\mu c-k,\ H_*=h^2-c^2-sk.\)
Then \(P\ge P(0)>.0007\) by integration and \(h^2\le2(1-b\min(s,4))\) by checking each endpoint and using convexity within each interval. In this note \(P\) denotes a drift coefficient; write \(\mathcal P\) for Gaussian perimeter.

For \(0<\alpha\le1\), let \(\psi(z)=(1+z)_+e^{-z}\) and
\[
 Y=Y_\alpha(s,b)=\int_\mathbb R(p_*+\tfrac12\ell\operatorname{sgn}t)
               e^{-t^2/2-bt}\psi(\alpha st)^{1/\alpha^2}\,dt ,
\]
extended at zero with \(e^{-s^2t^2/2}\), and
\[
 S=(1-s^2)H_*+\frac bR(2f_*f-f_*^2)
 -b\alpha s^2\left[\frac{s h^2}{1-b\min(\alpha s,4)}+P\right]
 -2.8 b s(s-4)_+ .
\]
If some \(L>0,\ \delta(s,b)\ge0\) satisfy
\[
              \Xi=S-L(Y-1)-\delta(s,b)(\alpha-a)\ge0                  \tag{121.2}
\]
for all \(s\ge0,\ 0\le\alpha\le1\) at that \(d,b\), the minimizer is a centered ball in this rank. Indeed (121.1) and the centered \(f\) and Simons \(P\) tests of T127 give
\(E\sum\alpha_i^2 S_i\le0,\ \alpha_i=\kappa_i/s\).
Here we used
\[
 \frac bU(Ef)^2\ge\frac bR(Ef)^2\ge\frac bR(2f_*Ef-f_*^2)
\]
with strict first inequality off the sphere: integration of \(D|x|^2=2(d-|x|^2+bu)\) gives \(U^2\le E|x|^2=d+bU\), and equality forces \(x=u\nu\) and constant \(u\). Weighted AM–GM in the two normal integrals at mass \(1/2\) gives \(E\sum\alpha_i^2Y_i\ge p_*/\mathcal P\ge1\) by the ball competitor. But pointwise \(\sum\alpha_i^3\ge1/\sqrt d=a\), so (121.2) makes \(E\sum\alpha_i^2S_i\ge0\), as required.

### Exact contact and analytic local sign

On the equal-curvature line \(\alpha=a,\ s=\sqrt d/R\) near \(b_*\), \(1-s^2=b a s\), hence
\[
 S=-\frac bR(f-f_*)^2,\qquad
 Y=\frac{p_*-\ell(F_n(R)-1/2)}{\rho_n(R)} .
\]
The latter follows by the change \(R+t\) in the chi density; \(F_n\) denotes the chi cdf. Thus both first derivatives **along the line** vanish at \(b_*\), since \(\ell(b_*)=b_*\), \(\rho'_n(r_*)=-b_*p_*\). All the following partials are evaluated at the contact \((s_*,a,b_*)\):
\[
 S_b=a s_*\left[\frac{2s_*^2}{1+s_*^2}f_*^2-\frac{h_*^2}{s_*^2}-s_* P(s_*)\right],
\quad Y_b=-\left(E\chi_n-r_*+\frac{b_*}{2p_*}E|\chi_n-r_*|\right),
\quad S_\alpha=-b_*s_*^2\left[\frac{h_*^2}{s_*^3}+P(s_*)\right].
\]
Use \(L=S_b/Y_b,\ \delta_*=S_\alpha-LY_\alpha'\), where \(Y_\alpha'\) means the partial derivative, and
\[
       \delta(s,b)=[\delta_*-1.7(b-b_*)]_+\min(1,(s/.9)^3).
\]
For large d, \(L>0,\delta_*>0\). Hence (121.2) has an exact double zero: the s derivative on either side vanishes by the equal-curvature identity, since \(d(\sqrt d/R)/db\ne0\). The remaining partials vanish directly. Corners of h do not cause a first-order loss.

There is an absolute \(\varepsilon>0\) such that (121.2) holds for all sufficiently large d when
\(|s-s_*|+|\alpha-a|+|b-b_*|<\varepsilon\), with equality only at contact. Here is the analytic check, including the positive-part corner. As \(a\downarrow0\), \(b_*=a/3+O(a^3),\ s_*=1-a^2/6+O(a^4),\ p_*=\pi^{-1/2}(1+O(a^2))\). Only the leading equivalents are needed: expand the density at \(\sqrt d\), proportional to \(e^{-t^2}(1+a t^3/3+O(a^2\mathrm{poly}(t)))\); integrating at \(0\) gives median shift \(a/6+o(a)\), by the Gaussian tails and the same Taylor formula on \(|t|\le a^{-1/8}\). For the stated orders the second coefficient is even, hence cancels between half-lines. At \(s=1\) the quadratic terms of \(Y\) in \((\alpha,b,\ell)\), with \(\ell\) regarded as a variable and \(p_*\to1/\sqrt\pi\), are
\[
           -\alpha^2/12+b^2/4-\ell b/2+\alpha(\ell/6-b/4).
\]
These follow by expanding \(\alpha^{-2}\log\psi(\alpha st)=-s^2t^2/2+\alpha s^3t^3/3-\alpha^2s^4t^4/4+\cdots\). The partials through order two extend continuously to \(\alpha=0\), uniformly near \(s=1,b=0\): on \(|\alpha st|\le1/2\) use the convergent series with polynomial derivative bounds, on the complementary tails any inverse powers of \(\alpha\) are bounded by powers of \(|t|\), and the two possible inverse powers of \(1+\alpha st\) and logarithms are absorbed by half of \(\psi^{1/\alpha^2}\) when \(\alpha\) is small (at the cutoff the first two derivatives vanish). The remaining Gaussian is integrable. Similarly \(Y(1,0,0)\to1,\ Y(s,0,0)\to\sqrt{2/(1+s^2)}\). Substitution yields
\(L\to4,\ \delta_*/a\to4/9-f(1)^2/3>0\).

For clarity set \(v=s-s_*,\ z=\alpha-a,\ w=b-b_*\). First replace \(\delta\) in the central cell by the constant \(\delta_*\). Taylor expansion from the exact double zero on each side gives
\[
 \Xi_{\rm const}=\eta_\pm v^2+3w^2-(f(1)^2+4/3)wz+z^2/3+
 o(v^2+z^2+w^2),
\qquad \eta_\pm=-3/2-2 H'_{*,\pm}(1)>0
\]
in the joint limit \(a,|v|,|z|,|w|\to0\); the derivatives of \(H_*\) are those of the limiting branches. Indeed \(H'_{*,\pm}(1)=2h_*h'_\pm-.2692+1.089(h'_\pm)^2\) for \(h'_-=-.265,\ h'_+=-.8\). The displayed quadratic is positive definite since \(0<f(1)^2+4/3<2\). For the actual \(\delta\), near contact its change contributes \(\theta w z\) for some \(0\le\theta\le1.7\), by the slope of the clipped affine function. Every intermediate quadratic remains uniformly positive definite. This proves the local sign and handles the moving clipping corner. 

**Remaining task.** The uniform neighborhood above is non-effective. The scalar sign on its complement, or an effective all-d version even in the indicated pressure range, has not been certified. Neither an unrestricted odd-sign minimizer nor a nonconvex minimizer is covered by this argument.

**Internal status.** The coordinator checked the exact equal-curvature identities and the local positive-definite Taylor quadratic through the moving clip. This checkpoint does not certify the exterior scalar region or remove the smooth convex, pressure, or rank hypotheses.
