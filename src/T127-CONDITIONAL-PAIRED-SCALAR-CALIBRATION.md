# T127. A paired scalar calibration for finite half nonattainment, pending scalar signs

**Implication only.** Suppose the scalar inequality (127.1) below holds for every \(s\ge0,\ 0<\alpha\le1,\ 0<b\le .06454\). Then there is no genuine finite dimension-free Gaussian half winner. The argument uses B049, T121, T124–126 and the elementary normal formula of V46. No numerical observation about the scalar function is itself a proof.

## Exact scalar data

Write \(c_*=1/\sqrt\pi\), \(C=1.50\), \(\psi(x)=(1+x)_+e^{-x}\). Put
\[
 Y_\alpha(s)=\int_{\mathbb R}(c_*+Cb\,\operatorname{sgn}(t)/2)
                     e^{-t^2/2-bt}\psi(\alpha st)^{1/\alpha^2}\,dt.
\]
The continuous \(\alpha=0\) extension uses \(e^{-s^2t^2/2}\). Let \(c=.455,\ \mu=.35\). Define the continuous piecewise-affine \(h\) by \(h(1)=1.215\) and the following slopes on consecutive intervals, with exact decimal constants:
\[
\begin{array}{c|rrrrrrrrrrr}
 \text{right endpoint}&.2&.4&1&1.03&1.65&2&2.5&3&4&5&\infty\\
 h' &0&-.12&-.25&-.8&-.4&-.3&-.2&-.14&-.10&-.06&0 .
\end{array}
\]
Set
\[
 k(1)=1.215^2-1-c^2=.2692,\qquad
 k'=-(1+.089s)(h')^2,\quad
 P=\mu^2 s+2\mu c-k,\quad H_*=h^2-c^2-sk .
\]
In this note P is a scalar drift coefficient, not the Gaussian perimeter. For checks,
\(h(0)=1.389,\ k(0)=.311993146,\ P(0)=.006506854,\ h(5)=.508,\ k(5)=.0462582385\),
and \(H_*(1)=1\). The required single **nonnegative** sign is
\[
 \Xi=(1-s^2)H_*+.307 b^2
   -b\alpha s^2\left[\frac{1.015 s h^2}{1-b\min(\alpha s,4)}+P\right]
   -4(Y_\alpha(s)-1) \ \ge\ 0.                                      \tag{127.1}
\]
Thus intervals and α-corners can use nonstrict inequalities. The current planned partition is \(0\le s\le.8\), \(.8\le s\le1.2\) with \(\alpha\le.35\) or \(\alpha\ge.35\), and \(s\ge1.2\).

## Geometry with all gradient signs retained

Suppose there is a finite half winner. Work on its compact convex essential boundary in T124 notation, \(H=u-b,\ s=|A|,\ q=s^2,\ a=\operatorname{tr} A^3/s^3,\ K=|\nabla A|^2-|\nabla s|^2\ge0\). The scalar \(h=h(s)\) of (127.1) is even and Lipschitz, so (126.1) gives, pointwise estimating the gradient part under the expectation,
\[
 E[(1-q)h^2]\le E\left[(1+.089s)(h')^2|\nabla s|^2
              +1.015b\,h^2\sum_i\frac{\kappa_i^3}{1-b\min(\kappa_i,4)}\right].
\]
Indeed \(1.015b/(1-4b)\le1.015\cdot .06454/(1-4\cdot .06454)<.089\) and \(\kappa_i\le s\). The chain rule holds a.e.; on a positive-measure preimage of a corner of h the gradient of s vanishes almost everywhere there. Smooth approximation on the compact range of s justifies the test.

For \(f=\mu s+c\), ordinary even stability on \(f-(Ef)u/U\) gives
\[
 E[(1-q) f^2]\ge \frac bU(E f)^2-\mu^2 E|\nabla s|^2 ,
\]
dropping \(2E(f-(Ef)u/U)^2\) from the right. In fact by (126.3), \(Es=1-(X+E(s-1)^2)/2>.94\); using R27 \(b U\le2\) the positive term is strictly larger than \((.35\cdot.94+.455)^2 b^2/2=.307328 b^2\).

Finally \(P\ge P(0)>0,\ P'=\mu^2+(1+.089s)(h')^2\). Pair \(\mathscr D s=(1-q)s-ba s^2+K/s\) against P and integrate by parts exactly:
\[
 E[(1-q)sP]=E[b a s^2 P-(K/s)P-P'|\nabla s|^2] .
\]
This holds also for this continuous piecewise smooth P. Add the first inequality, subtract the second, add the identity, and use \(h^2-f^2+sP=H_*\). **All** gradient terms cancel; the remaining \(-(K/s)P\le0\) is favorable. This gives
\[
 E\left[(1-q)H_*+.307 b^2-
  \sum_i\alpha_i^2 b\alpha_i s^2
  \left(\frac{1.015\,s h^2}{1-b\min(\alpha_i s,4)}+P\right)\right]<0
\]
where \(\alpha_i=\kappa_i/s\) and \(\sum_i\alpha_i^2=1\). The strict sign is from the .307328 vs .307 margin.

By the V46 normal formula at half mass, weighting exterior and interior nearest-foot tube integrals by \(c_*\pm Cb/2\) and applying weighted AM–GM to the principal factors,
\[
 1\le c_*/P_{\rm Gauss}\le E\sum_i\alpha_i^2Y_{\alpha_i}(s).
\]
Both volume coefficients are positive. Therefore (127.1) would give the contradiction \(E\sum_i\alpha_i^2Y_{\alpha_i}(s)<1\). Neither the half nonattainment conclusion nor any scalar claim beyond this implication should be inferred from sampled values alone.

**Independent geometric and local checks (coordinator).** The pressure, stationarity and even stability gradient coefficients cancel as written. At the junction \(\delta=s-1\), as \((\delta,b,\alpha)\to(0,0,0)\), direct expansion of the original integral gives
\[
 Y_\alpha(1+\delta)
  =1-\delta/2+\delta^2/8-b^2/2-\alpha^2/12
    +o(\delta^2+b^2+\alpha^2).
\]
The \(b\alpha\) term cancels for \(C=3/2\). This expansion can be justified by truncating at \(|t|\le\alpha^{-1/10}\), expanding \(\log(1+\alpha st)\) there through order four, and using the Gaussian tail outside. The \(\delta^2\) coefficient in \(\Xi\) is .117275 to the left and 1.53248 to the right. Its remaining quadratic is \(2.307b^2+\alpha^2/3-[1.015(1.215)^2+.1718]b\alpha\), which is positive definite. Thus the triple junction has a genuine local margin, without an explicit radius from this argument. No assertion about the rest of the scalar domain follows.
