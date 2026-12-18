# B153. The quarter-pressure roof after the .22 comparison

At actual T133 positive maximizing contacts with \(.22<b\le.25\), use the R179 **quarter-pressure refinement**, S98zzj \(Z\prec .906M\), R245 inverse tangent, and R246 (independently cold-checked). Write \(X=x_{\rm ref}/b,\ y=a/b,\ \delta_*=X-y,\ \ell=L/T\). The B119/B120/R240 mechanism gives
\[
 T<3.100\,\delta_*,\qquad
 L<1.855\,\delta_*,
 \qquad
 2.09(1+.25/.597)\delta_*>T[1+.385\ell-.25r\sqrt{\ell/.9375}].
\]
Under \(\ell\ge.375\), R246's relative estimate gives
\[
 \frac{\operatorname{tr}\mathcal R}{\Lambda}>
 .3164,\qquad L<1.586\,\delta_*,
 \qquad \frac{c}{b\sqrt{tL/\Delta}}>1.1361
\]
in T149's notation for the last bound. These are necessary estimates and a conditional directional gain, not a higher-pressure comparison.

Indeed \(b/2\le a\le b\), so \(1-B\ge.9375\). R245 gives \(\operatorname{Sym}(SM^{-1})\succeq.471 b I\), hence the inverse tangent \(\operatorname{tr}(\mathcal K(Z)-S)\ge(1+.471b^2)^2\operatorname{tr}\mathcal R\). From B146, the square of the directional multiplier, and also the amplification of \(\Lambda\) in the lower \(\mathscr W\) budget, are at least \(1+(.9375)^2(1+.471(.22)^2)^2(.3164)\). The normal bound follows from \(\min(.330,.3442-.01042/.375)>.3164\) in R246. T134 with the B119 cut \(W(1)\) has \(W(1)\ge(1-.25(.906))/(1+.906)\,\mathscr W/b\). As in B147, \((b+\omega)/(b+\omega q_*)\) is largest at \(b=.22,\omega=.76\), giving the two stated coefficients with and without the normal gain. For the T estimate, \(0\le r\le1\); completing the displayed square gives its bracket at least \(1-.25^2/[4(.385)(.9375)]\). The ratio of the displayed leading coefficient to this lower bound is less than 3.100. In particular the tighter \(L<1.586\delta_*\) is valid on both ratio cases: below .375 use \(L<.375(3.100)\delta_*\).

For a tighter explicit **support roof**, only the five actual cylinder ties below are possible (\(k=17,\ldots,21\)) after B151. The outward data follow by substituting the lower mass endpoint from B152-ties.py in the pressure and reciprocal-radius formulas:
\[
\begin{array}{c|rrrr}
 k& b_{\min}^-&b_{\max}^+& b_k^- & x_k^+ \\ \hline
21&.22000&.22054&.220520&.218162\\
20&.22423&.22610&.226080&.223544\\
19&.23008&.23210&.232079&.229344\\
18&.23641&.23860&.238581&.235621\\
17&.24330&.24568&.245663&.242441
\end{array}
\]
Here \(b_k^-\) is a lower bound on the upper endpoint of the pressure chord, and \(x_k^+\) is an upper bound at that endpoint. Integrating R240 on the actual chord gives
\[
            X < X_k(b):=3-\frac b2+
                \frac{x_k^+-3b_k^-+(b_k^-)^2/2}{b}.
\]
The roof increases with b on each displayed interval; this follows directly by differentiating, using the exact table. Use it on the same pressure box as \(T,L,r\), rather than obtaining five independent worst-case cuts. In particular \(y<X_k(b_+)-\max\{T_-/3.100,L_-/1.586\}\) when the lower ratio cut applies. No approximation of an actual minimizing shape enters these inequalities.
