# S98f. A finite-curvature-list width refinement at a hypothetical finite dimension-free half winner

**Consequence under B048, B049 and T121’s setup.** Any finite winner for the dimension-free half-mass value has essential rank at least **79**. This is not a conclusion about half-mass minimizers in a general prescribed ambient dimension. It does not exclude all finite ranks.

Let \(d=r-1\) for essential rank r and suppose \(d\le D=77\). The earlier reductions give a smooth compact convex centrally symmetric core with \(r\ge3,\ H=u-b,\ 0<b\le B=.06454,\ m=1/2\), and boundary probability perimeter \(P\le c=1/\sqrt\pi\). Let \(v=\sum\kappa_i^2\), and let E denote probability-normalized Gaussian boundary measure.

**Curvature compression.** The function
\(x\mapsto\log(1+t\sqrt{x})-t\sqrt{x}\)
is convex on \(x\ge0\) since its derivative is \(-t^2/[2(1+t\sqrt{x})]\). Pad the principal curvature list by zeros to length D and apply Jensen in the squared curvatures. The exact exterior tube formula for a compact convex body therefore gives
\[
 P E F(v)\le \tfrac12,\qquad
 F(v)=\int_0^\infty e^{-Bt-t^2/2}(1+t\sqrt{v/D})^D e^{-t\sqrt{Dv}}\,dt.
\]
Here B replaces b only to lower the kernel. This finite-D comparison is stronger than the limiting Gaussian kernel.

**Laplace chord.** As in T121, take \(v_0=.9255\). The functions \(F\) and \(-F'\) are log-convex. For F this follows by integration of the log-convex positive integrand (Hölder); for \(-F'\) its integrand is the same times \(t^2/[2(1+t\sqrt{v/D})]\), another log-convex factor. The latter log-convexity is strict for positive v. We verify below
\[
 F(v_0)>\sqrt\pi/2,\qquad
 F''(v_0)/(-F'(v_0))\ge(-F'(v_0))/F(v_0)> 2B^2 .
\]
Indeed the middle comparison is log-convexity, \(F(v_0)<1.26\), and
\(-F'(v_0)>.4\cdot .35\cdot .36/2.22>.022\)
by integration just on \([.6,1]\): the undifferentiated integrand is at least \(e^{-Bt-(1+v_0)t^2/2}>.35\).

For \(0<z\le 2B^2\), put \(\lambda=e^{-zv_0}/(-F'(v_0))\). The function \(e^{-zv}/(-F'(v))\) is strictly log-concave, increasing at \(v_0\), and tends to zero at infinity (bound \(-F'\) below by a fixed multiple of \((1+v)^{-3/2}\) using \(0\le t\le1/\sqrt{1+v}\)). Thus \(e^{-zv}-z\lambda F(v)\) has a global maximum at \(v_0\): its derivative has signs \(+,-,+\), and the limit zero at infinity is strictly less than its value there. Averaging and using the positive intercept at \(v_0\) yields
\[
 P E e^{-zv}\le P(e^{-zv_0}-z\lambda F(v_0))+z\lambda/2
           \le c e^{-zv_0}.
\]
On inward signed distances \(0<s\le2b\) use the usual nearest-foot inequality \((1-s\kappa_i)_+e^{s\kappa_i}\le e^{-s^2\kappa_i^2/2}\), and the last inequality at \(z=s^2/2\). This bounds the offset perimeter by \(c\exp(bs-(1+v_0)s^2/2)\). Other offsets are at most P as in B048. The same signed-distance sweepout and modal width lower bound as in T35–36/B048 and T121 now give
\[
 p_{78}\le p_r\le c\exp\{B^2/(2(1+v_0))\}.
\]
This is impossible: with \(y=(77+B^2/(1+v_0))/128\), the squared ratio of the leftmost and rightmost expressions is
\[
 \frac{\pi\,77^{77}}{2^{76}(38!)^2\exp(128y)}>1.000001 .
\]
For example use \(\pi>3.1415926\) and
\(e^y\le\sum_{j=0}^{14}y^j/j!+y^{15}/(15!(1-y/16))\).

**The exterior numerical inequality.** This last verification of \(F(v_0)>\sqrt\pi/2\) needs only two moment bounds. Put \(a=(1+v_0)/2=.96275,\ k=\tfrac34\sqrt{v_0/D}\),
\(\lambda_0=v_0^{3/2}/(3\sqrt D)\) and \(L(x)=1-x+x^2/2-x^3/6\). As in T120,
\(\log(1+x)-x+x^2/2\ge x^3/[3(1+3x/4)]\)
by integrating \(s^2/(1+s)\) and using Jensen with weight \(s^2\). Hence the kernel is bounded below by
\[
 e^{-Bt-at^2}\left(1+\frac{\lambda_0 t^3}{1+kt}
              +\frac{\lambda_0^2 t^6}{2(1+kt)^2}\right).
\]
Integrate the first term using \(e^{-Bt}\ge L(Bt)\). For the others use Jensen on the convex decreasing \(e^{-Bt}/(1+kt)^j,\ j=1,2\) with weights \(t^3 e^{-at^2},t^6 e^{-at^2}\), respectively. Their means are \(3\sqrt\pi/(4\sqrt a)<1.36\) and \(16/(5\sqrt{\pi a})<1.90\). We get
\[
 \begin{split}
 F(v_0)\ \ge{}&
 \frac{\sqrt\pi}{2\sqrt a}-\frac{B}{2a}
 +\frac{B^2\sqrt\pi}{8a^{3/2}}-\frac{B^3}{12a^2}\\
 &+\frac{\lambda_0}{2a^2}\frac{L(1.36B)}{1+1.36k}
 +\frac{15\sqrt\pi\,\lambda_0^2}{32a^{7/2}}\frac{L(1.90B)}{(1+1.90k)^2}\\
 >{}&.87064+.01503+.000718=.886388>\sqrt\pi/2 .
 \end{split}
\]
All the last bounds use only \(3.1415926<\pi<3.1415927\) and positive square roots (or squaring comparisons).

An optional strengthening on inward levels replaces the chord numerator by the derivative in v of \(\exp(-s^2v/2-s^3v^{3/2}/(3\sqrt D))\), using Jensen in \(\kappa^2\) on the inward log as well and keeping the cubic term. It is not needed here; **no claim that the same constants reach rank 80** is made.

**Internal review.** The coordinator independently checked the convex function of squared curvatures, two log-convex kernels and strict global intercept, and replayed all two-moment and rank-78 scalar bounds [over exact rationals](S098F-finite-curvature-width-check.py). The finite-list bound is not a proof against rank 79 and higher.
