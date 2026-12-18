# G124. Effective second derivatives of the V87 angular-tube expansion

We give an analytic local control lemma for the scalar comparison, with no quadrature. Use V87 §1's Y with the coefficient C now variable in \([1.498,1.5]\), \(0<\alpha\le .16,\ 0\le b\le .05,\ s>0,\ \rho=\max(\alpha,2b)\). This covers the actual rank-matched integrand with tilt \(1.5b\) after multiplication of Y by \(p_*/c_*\), setting \(C=1.5c_*/p_*\) (G122 bounds \(1\le p_*/c_*<1.00072\)). Write
\[
 r=Y-F-\sum_{i=0}^2 f_i\alpha^{2-i}b^i-\sum_{i=0}^4 J_i\alpha^{4-i}b^i .
\]
Use exactly V87's definitions with that C throughout, except that \(f_1=s^3(2C/3-F)/p^2\) (the original formula substituted \(C=1.5\)). Then
\[
\begin{array}{c|ccc}
 & |r|&|r_s|&|r_{ss}|\\ \hline
 \text{upper}/\rho^6 &.8&.83&4.4\\
\end{array}
\quad
 |r_\alpha|\le4.3\rho^5,\quad
 |r_{s\alpha}|\le4.5\rho^5,\quad
 |r_{\alpha\alpha}|\le22\rho^4 .                                    \tag{124.G}
\]

**The residual equation.** The V87 derivation is linear in the tilt constant. Either differentiating its formulas directly or Taylor expanding the defining ODE at \(b=\alpha=0\) gives
\[
 Lr=R=-\sum_{i=0}^6 R_i\alpha^{6-i}b^i,\quad
 R_i=L_1J_i+L_2J_{i-1}+L_3J_{i-2},\quad
 L=L_0+\alpha^2 L_1+\alpha b L_2+b^2 L_3 .
\]
Consider the new variable \(y=\tfrac12\log(1+s^2)\), \(v=s^2/p,\ w=s/p,\ p=1+s^2\), so \(dy/ds=w,\ w^2=v(1-v)\). The operators become
\[
 L_0=\partial_y+1,\quad
 L_1=-v^2(1-v)\partial_{yy}+w^2(4v-3)\partial_y,\quad
 L_2=w(2v-1)\partial_y+2w(1-v),\quad L_3=1-v.
\]
Write \(L=-D\partial_{yy}+B\partial_y+K\). The direct bounds
\[
 B\ge.976,\quad 1\le K\le1.011,\quad
 |B_s|\le.08,\quad |K_s|\le.023,\quad
 B-D_y+D w_y/w\ge.944
\]
follow from \(0\le w\le.5,\ |w_s|\le1,\ |v_s|\le.65,\ |D_y|\le\alpha^2,\ |D w_y/w|\le\alpha^2/4\). Also
\[
  |R_i|\le.4,\qquad |\partial_s R_i|\le2\qquad(0\le i\le6)           \tag{124.H}
\]
by the short coefficient check below. Thus
\[
 |R|\le.8\rho^6,\quad|R_s|\le4\rho^6,\quad
 |R_\alpha|\le4.013\rho^5,\quad |R_{s\alpha}|\le20.063\rho^5,\quad
 |R_{\alpha\alpha}|\le17.55\rho^4
\]
by summing the respective geometric-series bounds with \(b/\rho\le1/2\).

**Resolvent bounds.** If \(Lf=g\), then
\[
 \|f\|\le\max\{\|g\|,|f(0)|,|f(\infty)|\},\quad
 \|f_y\|\le(\|g\|+1.011\|f\|)/.976,\quad
 \|\partial_s f_y\|\le(\|g_s\|+.586\|f_y\|+.023\|f\|)/.944 .
\]
Here norms are suprema over positive s at fixed \(\alpha,b,C\). The first is the usual interior maximum principle. For the second integrate the scalar equation \(-D z_y+Bz=g-Kf\) backwards from infinity with \(z=f_y\); for the third differentiate this equation in s and apply the same estimate, since
\[
 -D(\partial_s z)_y+(B-D_y+D w_y/w)\partial_s z
 =g_s-(B_s+K w)z-K_s f.
\]
In each case a bounded solution has no terminal contribution after the integrating factor is applied, since \(D\) is bounded and the drift bounded below. At infinity the requisite boundedness for r and its first two \(\alpha\)-derivatives follows by substituting \(z=st\) in the defining integral: all integrations against \(\psi(\alpha z)^{1/\alpha^2}\) and its first two \(\alpha\)-derivatives converge at fixed \(\alpha>0\) with polynomial factors, including after y-differentiation for large s. At s=0 the only residual is the degree-four remainder of \(\sqrt2 e^{b^2/2}-Cb^2\int_0^1 e^{(1-t^2)b^2/2}dt\), of absolute value below \(b^6\) by Taylor, independent of \(\alpha\). The cutoff causes no derivative terms as \(1/\alpha^2>39\).

Consequently
\[
 \|r\|\le.8\rho^6,\quad\|r_y\|\le1.65\rho^6,\quad
 \|\partial_s r_y\|\le5.3\rho^6 .
\]
These imply the s bounds in (124.G) and \(\|L_1 r\|\le3.9\rho^6,\ \|L_2r\|\le1.625\rho^6\) via \(v^2(1-v)/w=vw\le1/2\). Now \(L r_\alpha=F_1=R_\alpha-2\alpha L_1r-b L_2r\), hence \(\|F_1\|\le[4.013+(7.8+.813)\rho^2]\rho^5\le4.3\rho^5\); thus \(\|r_\alpha\|\le4.3\rho^5,\ \|\partial_y r_\alpha\|\le8.9\rho^5\).

To bound the final derivative without losing a singular power of \(\alpha\), rewrite
\[
 \alpha F_1=\alpha R_\alpha-2(R-r-r_y)+\alpha b L_2r+2b^2 L_3r .
\]
After one s derivative, the norm on the right is bounded by
\[
 [20.063+2(4+.825+5.3)+.008(1.65\cdot1.65+.5\cdot5.3+2.65\cdot.8+.825)
                       +.005(.65\cdot.8+.825)]\rho^6 <40.5\rho^6.
\]
Thus \(\alpha\|\partial_s\partial_y r_\alpha\|\le48.6\rho^6\). Finally,
\[
 Lr_{\alpha\alpha}=R_{\alpha\alpha}-2L_1r-4\alpha L_1 r_\alpha-2b L_2r_\alpha .
\]
The right has norm at most
\([17.55+\rho^2(7.8+4(.5\cdot48.6+.75\cdot8.9)+.5\cdot8.9+4.3)]\rho^4<22\rho^4\).
The maximum principle finishes (124.G).

**Coefficient details for (124.H).** Use V87 §3's substitution \(s=2x/(1-x^2)\), \(\partial_y=(1-x^4)\partial_x/(4x)\), \(\partial_s=w\partial_y\). For transparency the J expressions are those in G123 with the purely rational parts inside the \(J_1,J_2\) brackets multiplied by \(2C/3\), and with \(J_3=w^3(4C/3-5F/6)\), \(J_4=(F/8-C/3)/p^2\). Multiply \(.4\pm R_i\) by \((1+x^2)^{19-2i}\), and \(2\pm\partial_sR_i\) by \((1+x^2)^{21-2i}\), giving polynomials of respective degrees at most \(38-4i,\ 42-4i\). On each of the five equal subintervals of \([0,1]\) use the Bernstein coefficients at the indicated degree as in V87. The following are uniform lower bounds over all five pieces, both signs and both C endpoints (affine dependence); \(\sqrt2\) may be rounded down to 1.414213562373095 and \(10^{-15}\) times the absolute multiplier subtracted in each power coefficient.
\[
\begin{array}{c|rrrrrrr}
 i&0&1&2&3&4&5&6\\\hline
 .4\pm R_i&.39&.39&.39&.24&.087&.054&.076\\
 2\pm \partial_s R_i&1.99&1.99&1.99&1.15&.62&.23&1.82
\end{array}
\]
These are elementary scalar polynomial bounds, not a global comparison; they allow exact tangency of tube derivatives without replacing the sphere intercept by a Taylor surrogate.

**Independent directed replay.** The coordinator used exact rational polynomial expansions and directed bounds (1.414213562373095<sqrt2<1.414213562373096), replacing each signed monomial before compactification. For both tilt endpoints, both signs and all quintiles, the value minima by row were .4, .4, .4, .24465060, .08733197, .05486614, .07677669 (downward display); the derivative minima were 2, 2, 2, 1.15385406, .62152002, .23743686, 1.82993541. This verifies the signs used in the local derivative estimate, not any global fixed-dimension inequality.
