# R230. A reduced clip at very large radius through pressure .22

This is a **sufficient local scalar comparison**, not a claim of gradient or integrated coverage. Retain R210's notation but \(.20\le b\le.22,\ .10\le a\le b,\ B=ab,\ da^2\le1.40,\ 0\le m\le.54,\ 0\le C\le.58,\ 0\le\gamma\le.222\). For the paired pressure one has \(C+\gamma/2\le.69\) by R179; assume this inequality. Take \(0\le f_*\le.49,\ s^5W\le2,\ 0\le\nu\le.95,\ 0\le g(t)\le.36t^2\). For \(s\ge4\), the left side of R210 (210.1), **using local clip \(L=1.10\)**, exceeds
\[
 WG+.19+.003\mathcal D+.11s+.111s(s-1.10).              \tag{230.1}
\]
Thus the original gradient metric at 2.10 will dominate the local metric. The last cost in (230.1) suffices *provided* the operator calibration for the same trial fields gives \(b^2\Vert R_h\Vert_{\rm op}^2\le.111\), since \(\sum\kappa_i(\kappa_i-L)_+\le s(s-L)\). This is the only local clipping debit; choosing 2.10 unchanged in the cubic term would lose an essential cubic margin.

As in R210 put \(r=\beta^2[1+(.18+.40\beta+.30\beta^4)(1-\beta)]\) with \(\beta\) the clipped ratio \((z-.20)/(\theta-.20)\). Use \(\theta=.96\) at \(x\ge.38\) and any \(\theta\in[.93,.96]\) below. Retain the ordinary low/high blend component bounds
\[
 \begin{array}{c|ccc}
 & f\ \mathrm{lower}& |h|\ \mathrm{upper}& sP\ \mathrm{upper}\\
 L&.65s-.17965&.89s^{-.70}&j s^2+(.2079+I-j)s^{.18}\\
 H&.345+.735s&.68&.735^2s^2+.193s
 \end{array}
\]
where \(j=(.65^2+.0065)/1.82,\ I=1.06(.623)^2/1.58\). Subtract at least \(.12r(1-r)s\) from the last blended bound. These bounds include the unchanged T158 low fields with \(D\le0\), and \(h_H=1.28-.32E,\ P_H=.735^2s+.32^2E\) with \(E=t-.11t^2,\ t=\min(s,2.65)\). At small x allow replacing the displacement coefficient \(2.4(.96-z)_+\) by any smaller nonnegative one bounded by \(2.4(\theta-z)_+\).

The proof is R210's outer sign with these replacements. First
\[
 sY_\alpha\le2(.69)+.58\int_0^\infty e^{-v^2/2+.055v}\,dv<2.17
\]
by completing the square. Thus \(4(1-Y_\alpha)-WG-.19>1.55\) since \(V\le4/27\). Also \(\nu J\le.95(.36)x(x^{1/3}-x)\le.228(1-x)\). Use \(S\ge.896\) and the same \(.65\sqrt s,\ .68/\sqrt s\) majorants for \(s^{.18},h_L\) as in R210. Drop the positive B term. Increase b to .22 everywhere, using \(xz\ge a\), and take \(m=.54,\ B=.0484\) in the centered square. For \(z\ge\theta\) drop that square and the zero displacement. Otherwise, if \(z\le.20\) replace z by .20 as in R210; for \(.20\le z<\theta\) replace by \(Z=.20+.76\beta\), which increases the linear support argument weakly and has \(\theta-z\le.96-Z\). The lower difference \(f-.54(sZ+.0484)\) remains positive. For \(x\le.38\) test endpoints 0 and .38, obviating any need for a cap at the shifted Z.

For \(x\ge.38\) and actual \(z\ge.20\) let \(w=\min(z,.60)\) and
\[
 x\le X=1-C_0(w-a)^2,\qquad C_0=.85,.77,.69
\]
on the three ranges ending at .40, .50, and thereafter. This is R210's proof with \(e=(w-a)^2/1.40\); indeed \((1.5-.5e-\sqrt e)/1.40\) still exceeds these constants by the respective upper endpoints \(.09/1.40,.16/1.40,.25/1.40\). Here \(z\ge a\) and \(a\le.22\). The cap for a pure low field remains valid on replacing z by .96. At clipped-up z use \(x\le1\).

The comparison is affine in x; use \(0,X\), and 1 for clipped-up z, as well as .38. Multiply by \(t^8,\ t=s^{-1/2}\); use ordinary Bernstein coefficients at collected degrees in z,t,a, with t split at .25 and z intervals \([.20,.40],[.40,.50],[.50,.60],[.60,.96]\), and a pure low row. The companion keeps a harmless fourth parameter fixed to .65. All coefficients are nonnegative. For t-index at least two their lower bounds in the five rows, including the clipped-up alternative in the first, are respectively
\[
\begin{array}{c|rrrrr}
 t\le.25 &.000023&.0123&.0288&.0524&.1639\\
 t\ge.25 &.0015&.0040&.0046&.0110&.0610
 \end{array}
\]
(with the second line also checkable using the more conservative .0011,.0040,.0046,.0110,.0610 if taking all t-indices). This proves (230.1).