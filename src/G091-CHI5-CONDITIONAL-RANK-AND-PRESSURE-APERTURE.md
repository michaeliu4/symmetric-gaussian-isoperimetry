# G091. Conditional rank-five contact aperture

Geometry G87. The premise is **not established** by this packet. Use [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md) for the previous arc and [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) for the local attainment and compactness. The coordinator independently reran every exact radius, hazard, and pressure sign in the [aperture replay](G091-chi5-aperture-replay.py). [Output](G091-chi5-aperture-replay.out).

At a right-endpoint last deficit \(m_*=c\) one must not take a right derivative of the next branch as though it had slope \(-b_5(c)\). Instead the nearby dimension-free minima live after padding in one bounded finite ambient dimension by G029, making the local profile Lipschitz and differentiable a.e. The absolutely continuous deficit \(j_5-I_\infty\) is positive arbitrarily close to the endpoint and vanishes there. Choose differentiability points of positive deficit approaching the endpoint where its derivative is nonpositive, by integrating on the right portions of its positivity components. The chosen minimizers have pressures \(b\le b_5(m)\). After padding and BV compactness, perimeter convergence follows by continuity and minimality, so the first-variation equation passes to the limiting winner by strict local perimeter-measure convergence. This is the one-sided selected-contact pressure used in the aperture. It does not impose a slope from the wrong side on every minimizer at the knot.

## G87. A conditional next-step aperture: rank five

Write \(a=\tau_{56}\), \(c=\tau_{45}\), with G74 notation. Suppose \(I_\infty(c)=j_5(c)\), independently of how this is proved. If \(I_\infty\) dips strictly below \(j_5\) anywhere in \([a,c]\), there must be a selected limiting nonround smooth compact convex winner, also stable with free lines, with
\[
 a<m\le c,\quad P=j_5(m),\qquad
 6\le n\le28,\quad A_n^{-1}(H_5(m))<b\le\min\{b_5(m),2/\sqrt{n+1}\}.  \tag{87.1}
\]
At \(c\) one can drop 23–28; if equality on a left neighborhood of c is known, the selected contact has \(m<c\). There is **no claim** that the premise alone bounds all winners at c by \(b_5(c)\), or that the new arc is proved by this aperture.

Indeed repeat G74's limit procedure with left deficit winners. The flow bound on the limiting b and S59 remove ranks below 5; equality at 5 forces the same round core, and nearby lower deficits in the padded finite dimension are impossible by the strict stability window \(4<r_5^2<6\) and S49/S51. Higher round ties are impossible at \(m>a\) by ordered crossings. At the lower knot itself the analogous *nonround* contact exclusions would still be needed to classify all winners, and the rank-six round tie must be retained. The higher-rank ceiling follows from S53 and the edge bounds below. This argument is for the dimension-free infimum and its contact winners, not for unrestricted minimizers in each ambient dimension having no free direction.

The following strict bounds are convenient:
\[
\begin{gathered}
 .58908949<a<.58908950,\quad .60058488<c<.60058489,\qquad
 2.24519<r_5<2.26645,\quad 2.47197<r_6(a)<2.47198,\\
 .53797552<P<.54352304,\quad .89575<P/m<.92265,\qquad
 .46360776<b_5(m)<.50157430,\quad H_5(a)>1.32272848,\quad H_5(c)>1.34690828 .
\end{gathered}
\]
Throughout \([a,c]\), the following are strict lower bounds on b in (87.1).
\[
\begin{array}{c|rrrrrr}
 n&6&7&8&9&10&11\\\hline
 b>&.44929&.43824&.42935&.42200&.41577&.41041\\
 n&12&13&14&15&16&17\\\hline
 b>&.40574&.40160&.39791&.39459&.39159&.38884\\
 n&18&19&20&21&22&23\\\hline
 b>&.38633&.38401&.38187&.37988&.37802&.37628\\
 n&24&25&26&27&28\\\hline
 b>&.37465&.37312&.37167&.37031&.36901
\end{array}
\]
At c use G81's stronger first pressure row for the corresponding ranks 6–22. For \(n=23,\ldots,28\), respectively, all masses *at or above* the following cutoffs are excluded:
\[
 .59903,\quad .59698,\quad .59505,\quad .59322,\quad .59148,\quad .58984 .
\]

For scalar details, \(j_5-j_6\) at the stated endpoints for a is respectively \(>1.17\cdot10^{-10}\) and \(<-2.54\cdot10^{-11}\). Use G81 for c. All \(A_n\) at the listed pressure floors are \(<1.32272811\). At the six mass cutoffs \(H_5-C_n>.0000045\); \(C_{29}<1.321003\). These follow by the G74 recurrence through rank 29 at \(r\le6\), using the degree-145 series for \(e^{-r^2/2}\) in \(r^2/2\) and its integral with the next alternating error, \(\sqrt{2/\pi}\) bracketed to \(10^{-45}\), and radii bracketed to \(5\cdot10^{-14}\) or better. The quantitative aperture is not itself a nonround pressure comparison below those cutoffs.
