# V135. Conditional mean bound for the T158 blend, retaining the rank gain

Assume V131 and T157b. The same f of V131 including any shoulder \(Z_0\le .96\) satisfies the bounds below when \(100y\ge j\). The upper bound on \(10^4 E f\) is strict.
\[
\begin{array}{c|rrrrrrrr}
 j&84&85&86&87&88&89&90&91\\\hline
 10^4 Ef<&5123&5115&5107&5098&5089&5078&5068&5058\\
 j&92&93&94&95&96&97&98&99\\\hline
 10^4 Ef<&5047&5035&5024&5013&5002&4990&4983&4976
\end{array}
\]

Let \(Y=j/100,\ M=\min(1.323,1.290-.88(Y-.84),1.213-1.78(Y-.90),1.105-2.30(Y-.95),1.031-2.65(Y-.98))\). By T157b and V130,
\[
 V_A=da^2-1+B-b^2L\le M-.96-b^2 L,\qquad L\le L_0=1.174\cdot2.05(1-Y).
\]
Repeat V131 §1 with \(M-.96\) in place of .37. The coefficient on that term is \(.166/(1-1.16/9-.258/(9\sqrt{.96}))<.198\), and hence
\[
 R\le R_0=.198(M-.96)+.190L_0 .
\]
Put \(w=sz-.975=p-1+.025-B\). Since \(.963<m\le\sqrt{1-.84\cdot.0225}<.991\),
\(|m-.975|<.016,\ |m-.975(1.025-B)|\le .019625\);
the second difference lies between \(.000625+.465B-.04(.447+.525)/1.963\) and \(.000625+.475B\).
The V131 variance bound becomes
\[
 E(s-.975(1+w))^2\le .019625^2+b^2(\sqrt{R_0/1.92}+.016\sqrt{L_0/2})^2 .
\]

Use
\[
 f\le .4999+.222(s^2-1)-.115w+.646w^2+5(s-.975(1+w))^2 .
\]
This follows by exactly the elementary quadratic-majorant test of V131: at \(z=.20\) the derivative in w is negative, above .96 minimize freely in w, and in between use \(4AC-D^2\) for each s-quadratic \(As^2+Ds+C\). V135.py verifies the middle signs by rational Bernstein coefficients with minimum .00019514 and at most four halvings; the unrestricted high minima of the discriminant quadratics are all \(>.00288\). Consequently
\[
 Ef\le .4999-.115\cdot.025+.646(.015)^2+5(.019625)^2+
 b^2\left[-.107Y+.101L_0+5(\sqrt{R_0/1.92}+.016\sqrt{L_0/2})^2\right],
\]
using \(Q-1=-B-b^2L\) and \(Ew^2\le .015^2+b^2 L/2\). Both endpoints \(b^2=.0225,.04\) pass by squaring the single radical. This does not assert derivative or scalar closure.