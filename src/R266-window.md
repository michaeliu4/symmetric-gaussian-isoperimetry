# R266. The remaining window of the same twin polar

Assume the positive contact of R265, \(.20\le b\le .22\). By R265, S-OPTION-24a, T263b row 1 and S-OPTION-25,
\[
 D<.313,\quad\gamma<.665,\quad\lambda<.34,\quad
 y>.77,\quad 1-y>.579\gamma D,\quad\kappa<.46 .
\]
The following follows from exactly the same polar, evaluated now at one fixed scale:
\[
 \boxed{\quad\gamma<.604,\quad\lambda<.306,\quad D<.216,\quad t<.620.\quad}
\]
Thus T263b row 2 also gives \(y>\max(.78,.9618-.992D)\).

Take \(g=.492,\ B=.22,\ e=.46B^2\), so \(U\succeq gbI,\ b\|F^{-1}\|\le2.055\) as in S25. S24a gives \(\operatorname{Sym}G\succeq-.53bI\). The size bound of R265 §1 at \((\gamma_0,\ell)=(.665,.579)\) gives \(D<.26116\). Use
\[
 d_0=.262,\quad \omega=.188,\quad h=.168,\quad \rho=.388,\quad
 K=1.074,\quad m=.197,\quad n=.188,\quad R=.391 .
\]
Then (265.2) holds with actual \(\gamma\), improving \(.41\) to \(.47\) in the symmetric lower estimate and \(.009\) to \(.0013\) in the last estimate. Here are the checks:

* The translated square \(2(g-e)\omega+(g+.579\cdot.665)\omega^2-r\), with \(r=.665-g+1.508e\), is positive. The margins \(K(1-ed_0)-1-\rho h\) and \((h+B(y-g))(h-By\omega)^2-(1-g)KB\omega^2\) at \(y=.77,1\) all exceed .0000057. Also \(1.013\rho^2+ed_0<.159\).
* With \(L_1=.029,\ L_2=.00929,\ \alpha=.088\), the midpoint comparison of R265 gives \(\|G\|<.1961\). We have \(V<.035133<n^2\), and \(\|L_0-U\|\le[1.013K\rho/4+B/.841]ed_0<.00215\). The extra term \(B e\sqrt{.262(.159)}/.841<.00119\) suffices for the final root.

In (265.3) take \(s=.014,\ u=.96\), replacing \(\gamma\) by \(\gamma_*=\max(.604,\gamma)\) to relax all costs. The paired charge from the residual and \(\Lambda-v\) is at most
\[
 b^2[1.06u(\gamma_*-\lambda)-.385\lambda]
 \le .0484(1.06u)\gamma_*-.06788584\lambda
\]
because \(\lambda<.34\). Hence the same argument gives, with \(x=\gamma_*-.604\),
\[
 X\ge\gamma-E(\lambda),\qquad
 E(l)=.06217+.163x+(.01975+.033x-.06788584)l+.01634\sqrt{l/2}.
\]
For verification take (265.3) with \(.052\mapsto1.06B^2,\ 2.062\mapsto2.055,\ .41\mapsto.47,\ .009\mapsto.0013\). At \(x=0\), A,P,C are below .062162, .019749, .016331 respectively, with slopes below .1628, .0327 and equal to zero respectively.

Suppose \(\gamma\ge.604\). Use the T223.2 tangent comparison of R265 at \(l=\gamma/2\); the derivative of E there has magnitude below .038, so completing the square costs \(<.00014\). But
\[
 \gamma-\sqrt{\gamma/2}-E(\gamma/2)-.00014>0
\]
already at .604 with margin greater than .00033, and increases by differentiation. This is impossible. Now T225 with \(x=0\) implies \(\lambda\le(1+B^2/8)/4+E(\lambda)\), impossible for \(\lambda\ge.306\) by monotonicity and substitution. The size bound at \((.604,.579)\) gives \(D<.21549\). Finally T262 at .620 gives a right side below .61987.
