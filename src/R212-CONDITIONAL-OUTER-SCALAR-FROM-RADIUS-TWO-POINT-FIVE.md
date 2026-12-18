# R212. The large-radius bridge for every angle

This sufficient scalar lemma extends R210 down to \(s=2.50\). Use its pressure, curvature, \(M=1.33\), parameters, and **fixed .96** support threshold. Require \(0\le m\le.514,\ 0\le f_*\le.49,\ 0\le C\le.569,\ .149\le\gamma\le.201\) (the last two follow from R179). For the L and H blend require
\[
\begin{array}{c|ccc}
 & f\text{ lower}& |h|\text{ upper}&sP\text{ upper}\\ \hline
 L&.65s-.17965&.89s^{-.70}&j s^2+.210s^{.18}-.26s^{-1.4}\\
 H&.345+.735s&.68&.735^2s^2+.192s
\end{array}
\]
where \(j=(.65^2+.0065)/1.82\) and in the blend of \(sP\) subtract at least \(.12r(1-r)s\). These are met by the R210 fields with jumps .35 at 1.015 and .08 at 1.18: after retaining both delay corrections, the \(s^{.18}\) coefficient is
\[
 .2079+I-j-\sum_{(d,v)}v(d^{1.82}-1)/1.82<.20956,\quad
 (d,v)=(1.015,.57^2-.22^2),(1.18,.65^2-.57^2),\quad I=1.06(.623)^2/1.58>.26 .
\]
The claim only requires a nonpositive D correction.

Assume \(0\le\nu\le.95\), \(J=\sum_i\alpha_i(\alpha_i-x)g(\alpha_i)\) with \(0\le g(t)\le.36t^2\), and \(s^5W\le.700e^{1-s^{-2}}\). For \(.15\le u\le.222\) (or any \(0\le u\le.222\) such that \((x-u)^2\le x^2-.30x+.05\)), the **left side of (210.1)**, with full pressure denominator \(1-bL\), \(L=2.10\), exceeds
\[
 WG+.19(x-u)^2+.003{\cal D}+\min(.02(s-1)^4,.11s)
       +.169s[s-L(4-x)/3]_+ .                               \tag{212.1}
\]
Thus this applies to the paired active upper angle, if it lies in that interval. There is no additional angular pressure debit. Indeed \(\tau=\max\alpha_i\le x^{1/3}\) and
\[
 \sum_i\kappa_i(\kappa_i-L)_+
 \le s^2(1-L/(s\tau))_+\le s[s-L(4-x)/3]_+.
\]
This justifies the support-sensitive tail above given the B121 coefficient .169. The clipping threshold itself is constant. The assertion is at all angles but is independent of the other gradient, cost and profile steps.

## 1. Uniform radial lower bound

For \(s\ge4\) R210 suffices: the bounds on \(sP\) are stronger, \(\nu J\le.95\cdot.36x(x^{1/3}-x)\le.228(1-x)\), and \(.700e<2\). Continue with \(2.5\le s\le4\). At fixed t each product is nonincreasing with s. Hence using \(C+\gamma/2\le.67\), \(C-\gamma/2\le.495\) (if negative replace by zero), bound \(4Y_\alpha\) at \(s=2.5\). Under the probability law \(\alpha_i^2\), Jensen on
\(\log\psi(yt)/t^2=-\int_0^y v/(1+vt)\,dv\)
gives \(P_\alpha(y)\le\psi(yx)^{1/x^2}\) by concavity, including clipping. The right side is increasing in x on \(y>0\), decreasing on \(y<0\). For x between consecutive nodes in the table take respectively the right and left endpoints to bound the outward and inward contributions, in which \(P_\alpha(\pm y)\) is integrated against
\[
 1.6\cdot.67\,e^{-.08y^2-.06y},\quad
 1.6\cdot.495\,e^{-.08y^2+.08y},\quad y>0.
\]
Upper bounds:
\[
\begin{array}{c|cc}
 x &+&-\\\hline
 0&-&.9790\\
 1/4&1.3105&.8665\\
 1/2&1.4188&.7589\\
 1/\sqrt2&1.5014&.6772\\
 1&1.6070&-
\end{array}
\]
Thus \(4(1-Y_\alpha)>1.705\). For rational verification at \(x=1/\sqrt k\) write \(y=\sqrt k\,w\), giving \((1\pm w)^k\) times a quadratic exponential. Stop at \(w=1\) inward, respectively \(3,6,9,12\) outward as k decreases. At zero angle use \(e^{-y^2/2}\) and stop at 12. Each omitted tail before the constant prefactor is \(<10^{-5}\) by the tangent at 12 to the Gaussian log density (at zero use the combined exponent). Use \(1.4142135<\sqrt2<1.4142136\) in the favorable directions for an upper estimate. Integrate the even Taylor sum through 300 of the remaining exponential, using \(\int_0^h w^m=h^{m+1}/(m+1)\). For negative exponents this is an upper bound. In the inward case any positive exponent is less than 17; add the Taylor remainder bound \(e^{17}17^{301}/301!<10^{-100}\) (use \(301!\ge (301/e)^{301}\)). The remaining polynomial factor is at most one there, including the zero-angle case. The companion includes this correction and spells out the fixed polynomial moments.

## 2. One affine support estimate and the scalar sign

Put \(Z=\min(.96,z)\). For \(Z\ge.20\) use
\[
 x\le X_c=
 \begin{cases}
 1-1.05(Z-a)^2,& Z\le.50,\\
 .82-.88(Z-.60)-.68(.20-a),&.50\le Z\le.70,\\
 .545-1.27(Z-.85)-.95(.20-a),&.70\le Z\le.96.
 \end{cases}
\]
Indeed the R207 one-spike maximum at occupancy \(M/a^2\) gives
\[
 M^2x\le a Z(3M-2Z^2)+(M-2a^2)(M-Z^2)^{3/2}/\sqrt{M-a^2}.
\]
Here increasing occupancy only increases the maximum; decreasing z to .96 on that sector is safe by its negative derivative. Equivalently use the third moment at fixed first two moments, bounding all entries by the single-spike extremum and averaging the nonnegative cubic \((t_{\max}-t)(t-t_{\min})^2\) with the two extremal levels. For the three ranges the ordinary Bernstein coefficients of \(T=M^2X_c-a Z(3M-2Z^2)\) are respectively \(>1.25,.87,.30\) and those of \(T^2(M-a^2)-(M-2a^2)^2(M-Z^2)^3\) are \(\ge0,>.009,>.010\) on \(.075\le a\le.20\).

Charge \(WG\le.097\) by \(V\le4/27\) and monotonicity of \(e^{1-s^{-2}}/s\), and \(bs^3\nu J\le.0102s^3\) by \(x(x^{1/3}-x)\le4/27\). Take \(b=.20\) outside B, as \(xz-a\ge0\) by Cauchy. Drop the positive \(2Bf_*(f-f_*)\), take \(f_*^2=.49^2\), \(S=.90\) in \({\cal D}\), and \(.19(x^2-.30x+.05)\) for the angle charge. In the squared term take \(m=.514,\ B=.04\); the resulting argument stays positive for \(z\le.96\). For \(z>.96\) omit that square and the zero displacement, taking the pure low branch. For \(z<.20\) replace by .20 in both terms by monotonicity, using \(x\le1\) rather than the cap.

On this radial interval use the secant majorant \(.469-.084(s-2.5)\) for low h and the tangents at 2.5 rounded to \(1.18+.086(s-2.5)\), \(.277-.156(s-2.5)\) as upper and lower bounds for \(s^{.18},s^{-1.4}\). The reduced difference of the two sides is concave in x. Use its endpoints \(0,X_c\) (also 1 when clipped up). On \([2.5,2.85]\) charge \(.02(s-1)^4\) and test with both zero tail and the affine expression \(.169s[s-L(4-x)/3]\). On \([2.85,4]\) use \(.11s\) and the latter affine expression. Ordinary tensor Bernstein coefficients at collected degrees in \((Z,s,a)\), no other cuts, have minima exceeding the following (degrees at most \(16,5,4\)):
\[
\begin{array}{c|ccc}
 &\text{first, zero}&\text{first, affine}&\text{second, affine}\\\hline
 [.20,.50]\ \text{incl. clipped}&1.24&.913&.794\\
 [.50,.70]&.167&.075&.230\\
 [.70,.96]&.086&.021&.208\\
 \text{pure low}&.383&.390&1.53
\end{array}
\]
This yields (212.1). The replay uses rational arithmetic with printed decimals only as diagnostics.