# T124. Directional shape Jensen and a universal matrix price at half

Assume the genuine finite half-winner setting of B049/T121. Thus after removing free lines we have a smooth compact convex centrally symmetric core, \(H=u-b\), \(0<b\le .06454\), ordinary even volume stability, \(P\le c=1/\sqrt\pi\), and the signed sweepout bound \(P\ge c\exp(-b^2/(2\cdot1.854))\). Write \(s=|A|,\ q=s^2,\ X=1-Eq,\ U=E u,\ B=b/U,\ S=E\nu\nu^\top,\ T=E x\nu^\top=E A+bS\). Then, as a Loewner comparison, even without simultaneous diagonalization,
\[
                        S\prec 3T .                                        \tag{124.1}
\]
The useful consequence for the normal-covariance method V36 is that for arbitrary scalar \(f\), \(S_f=E f\nu\nu^\top\),
\[
 b\operatorname{tr}(S_f T^{-1} S_f)\le3 b E f^2 .
\]
Indeed \(T^{-1}\preceq3S^{-1}\) and \(S_f S^{-1}S_f\preceq E f^2\nu\nu^\top\) by Schur. Ordinary symmetry of the body gives \(S\succ0\) since all normals occur on the compact smooth convex surface.

### Two scalar budgets

Put \(m=Es,\ w=u/U-1,\ t=s-m\). For \(Q_c(f,g)\) the ordinary stability form on \(f-(Ef)u/U,\ g-(Eg)u/U\), the drift equations \(Lu=2u-b\), \(Ls=2s-b\operatorname{tr}A^3/s+K/s\), \(K=|\nabla A|^2-|\nabla s|^2\ge0\), give
\[
 \begin{aligned}
 Q_c(1,1)&=X-B-2Ew^2,\\
 Q_c(s,1)&=m(1-B)-Es^3+2E(t-mw)w,\\
 Q_c(s,s)&=bE\operatorname{tr}A^3-E K-2E(t-mw)^2-m^2B .
 \end{aligned}
\]
Consequently, writing \(J=Es^3\), the lower Cauchy bound on \(Q_c(s,1)\), then two-vector Cauchy with the remaining squares, give
\[
 J\le m(1-B)+\sqrt{(X-B)(bE\operatorname{tr}A^3-m^2 B)}
 \le m+\sqrt{X b J},\quad
 J\le (1-b/2)^{-1}.                                                       \tag{124.2}
\]
For the last step use \(m\le\sqrt{1-X}\le1-X/2\) and Young. In particular
\[
 E(s-1)^2(s+1)=J-m+X\le X+\sqrt{X b/(1-b/2)}.                           \tag{124.3}
\]

For each fixed unit \(e\) put \(v=E|Ae|^2,\ \alpha=E A(e,e)\). The exact exterior tube, log-Jensen with density \(2e^{-\tau^2}/\sqrt\pi\) on \(\tau\ge0\), and T120's two Jensen lower estimates on \(R(z)=\log(1+z)-z+z^2/2\) yield
\[
 3.093 b>3b+3\sqrt\pi\log(c/P)
 \ \ge\ 1.329 X+E\sum_i \frac{\kappa_i^3}{1+\kappa_i}
 \ \ge\ 1.329 X+\frac{v^2}{v+\alpha}
             +\frac{(1-X-v)^2}{1-X-v+U-b-\alpha}.                       \tag{124.4}
\]
Indeed the integral of \(R(\tau\kappa_i)\) has factor \(1/(3\sqrt\pi)\) times at least \(\kappa_i^3/(1+\kappa_i)\). The first strict bound uses \(3\sqrt\pi b/(2\cdot1.854)<.093\). For the last bound apply Cauchy with eigenvalue weights \((e\cdot e_i)^2\) and \(1-(e\cdot e_i)^2\) separately to \(\kappa_i^2=\sqrt{[\kappa_i^3/(1+\kappa_i)][\kappa_i+\kappa_i^2]}\), on the full product with surface measure. A zero denominator gives term zero. In particular \(X<2.33b<.151\).

### Testing the worst normal-to-position direction

If (124.1) fails let \(R_*\ge3\) be the largest eigenvalue of \(T^{-1/2}S T^{-1/2}\), choose a unit \(e\) solving \(S e=R_* T e\), and set \(\beta=bR_*, m_e=E\nu_e^2,\ C=2+X\). The S2 and S80 inequalities, respectively, are \(EA^2=E q\nu\nu^\top\succeq S-bST^{-1}S\) and \(CT\succeq b(I+2S)\). Thus
\[
 3b\le\beta\le C/3,\quad
 m_e\ge\beta/(C-2\beta),\quad
 v\ge (1-\beta)m_e,\qquad
 \alpha=b(1-\beta)m_e/\beta\le v/3 .
\]
Here \(m_e\le1\) gives the upper bound on \(\beta\). The function \(\beta(1-\beta)/(C-2\beta)\) increases up to \(C/3\), since its derivative numerator \(C(1-2\beta)+2\beta^2\) there is \(C(1-4C/9)>0\) and decreases up to there. Hence
\[
 v\ge v_0(X)=\frac{3b(1-3b)}{2+X-6b}.
\]

We claim \(X<1.30b\). Otherwise, by R27's \(bU\le2\), (124.4) gives
\[
 3.093 b > 1.329 X+.75v+b\frac{(1-X-v)^2}{2+b}.
\]
This right side increases with \(v\in[0,1-X]\), and after setting \(v=v_0(X)\) it increases with \(X\ge1.30b\) as \(-.08<v_0'(X)<0\) in this range. But \(v_0(1.30b)/b=3(1-3b)/(2-4.70b)>1.425\). Thus the right side divided by \(b\) is at least
\[
 1.329\cdot1.30+.75\cdot1.425+\frac{(1-.06454\cdot2.725)^2}{2.06454}>3.125 .
\]
This proves the claim and also \(v>1.425b\).

Finally \(0\le W=|Ae|^2/q\le1\) satisfies \(z=EsW\le\alpha\le v/3\) since \(A^2\preceq s A\). Cauchy gives \(Es^3W\ge v^2/z,\ EW\ge z^2/v\). It follows that
\[
 E(s-1)^2(s+1)\ge E(s-1)^2(s+1)W
 \ge v^2/z-v-z+z^2/v\ge16v/9>2.533b .
\]
This contradicts (124.3), whose right side is less than \((1.30+\sqrt{1.30/(1-.06454/2)}) b<2.46 b\).

This comparison controls a generalized covariance eigenvalue, not the largest principal curvature or \(\|S\|_{\rm op}\). The rank restriction, width and ordinary even stability are sufficient; no additional symmetry or commutator assumption enters.

**Internal review.** The coordinator checked the ordinary centered forms (with (Ls=2s-b,mathrm{tr}(A^3)/s+K/s)), the signed width normalization, the two separate angular Jensen terms, monotone pressure argument and final contradiction. This is a matrix condition on the finite half alternative, not a principal-curvature threshold.
