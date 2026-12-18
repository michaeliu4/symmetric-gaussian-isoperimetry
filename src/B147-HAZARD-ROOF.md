# B147. Keep the actual hazard roof in the pressure and defect budgets

Under B119–B120, B145, R172 and S98zze, at an actual positive T133 maximizing contact with \(.20\le b\le.22\), write \(y=a/b,\ X=x_{\rm ref}/b,\ \delta_*=X-y,\ \ell=L_0/T,\ r=\sqrt{(T-k_{\rm der})/T}\). Here \(k_{\rm der}\) is the curvature-gradient moment, not the integer cylinder rank. Then
\[
 L_0<1.736\,\delta_*;\qquad
 L_0\ge.10\ \Longrightarrow\ L_0<1.580\,\delta_*;\qquad
 T<2.958\,\delta_*.
\]
More locally,
\[
 2.09(1+.22/.597)\delta_*>
 T\,[1+.35\ell-.22r\sqrt{\ell/.9516}].
\]
These strengthen necessary restrictions in R162 and R173, not the value comparison.

**Damping budget.** In B119's exact exterior loss, keep the actual x as in B120:
\[
 \Lambda+\omega W(1)<(b+\omega)b\,\delta_*,
 \qquad .597<\omega<.76.
\]
Use T134 matrix compression, \(Z\preceq cM,\ c=.782\), to give
\[
 W(1)\ge \frac{1-bc}{1+c}\frac{\mathscr W}{b},
 \quad \mathscr W=b\,\operatorname{tr}(Z-aM)(M-bZ)^{-1}(Z-aM).
\]
Now \(\mathscr W=\Lambda+(1-B)^2\operatorname{tr}(\mathcal K(Z)-S)\ge\Lambda\); at \(L_0\ge.10\), S98zze and its inverse tangent yield \(\mathscr W>\Lambda[1+.168(1.008)^2(.9516)^2]\). Replace the factor on \(L_0\) in \(b L_0+\omega W(1)/b\) by \(b+\omega q_*\), where \(q_*=(1-.22c)/(1+c)\) with or without the foregoing normal factor. The ratio \((b+\omega)/(b+\omega q_*)\) is maximized at \(b=.20,\omega=.76\), giving the first two assertions. For the T estimate use B119's signed upper bound
\[
 T< 2.09(1+b/\omega)\delta_*+
 b[(1-2.09/\omega)L_0+\sqrt{L_0(T-k_{\rm der})/(1-B)}].
\]
Keeping the last two terms gives the local statement. Maximizing their sum in \(\sqrt{L_0}\) and using \(2.09/\omega-1\ge1.75\) bounds it by \(.22 T/(4\cdot1.75\cdot.9516)\), giving \(2.958\).

**Coupled roof.** The only possible tie indices here are \(j=21,\ldots,25\), by S98s, B135 and V150. The companion rigorously brackets the endpoint masses using the chi integrals at two rational bracketing masses. For each j it gives lower pressure \(b_{\min}^-\), upper pressure \(b_{\max}^+\), a lower bound \(b_j^-\) for the upper endpoint pressure, and an upper bound \(x_j^+\) on the reciprocal radius at this endpoint. Entries are outward bounds, not point estimates.
\[
\begin{array}{c|rrrr}
 j&b_{\min}^-&b_{\max}^+&b_j^-&x_j^+\\\hline
21&.21880&.22053&.22052&.218162\\
22&.21375&.215361&.21535&.213152\\
23&.20903&.21055&.21053&.208471\\
24&.20461&.206031&.20602&.204085\\
25&.20046&.20180&.20178&.199966
\end{array}
\]
From B145 use \(dx/db>2.19\) before .22 and \(>2\) after .22 on this segment. Therefore
\[
 X < X_j(b):=2.19+(x_j^+-c_j)/b,\quad
 c_{21}=2b_{21}^-+.19(.22),\qquad c_j=2.19 b_j^-\quad(j>21).
\]
Each roof is increasing in b, so using a box's \(b_+\) is safe. In a joint \((b,T,\ell,r)\) estimate subtract the stronger of the two damping deductions from this **same** roof, rather than taking separate worst-case support and variance endpoints. The old unconditional B120 roof is also available.

The exact companion checks only the five scalar candidate tie intervals inherent in this pressure band, by Taylor bounds and monotonicity, plus the displayed rational constants. No search over bodies or dimensions is part of the proof. Author derivation and exact checks complete; independent audit requested.


Internal cold pass: Rank independently rederived both damping estimates and the roof and replayed all five exact pressure brackets; the weakest density sign exceeds 4.24769e−12.
