# T124–125. Directional shape Jensen and weighted inverse normal regression at half

This is a necessary condition for any genuine finite dimension-free half winner. The argument gives spectral and integral pressure estimates, not an exclusion of such a winner. It uses the previously established width, pressure and regularity inputs but no list of additional scalar certificates.

Assume the genuine finite half-winner setting of B049/T121. Thus after removing free lines we have a smooth compact convex centrally symmetric core, \(H=u-b\), \(0<b\le .06454\), ordinary even volume stability, \(P\le c=1/\sqrt\pi\), and the signed sweepout bound \(P\ge c\exp(-b^2/(2\cdot1.854))\). Write \(s=|A|,\ q=s^2,\ X=1-Eq,\ U=E u,\ B=b/U,\ S=E\nu\nu^\top,\ T=E x\nu^\top=E A+bS\). Then, as a Loewner comparison, even without simultaneous diagonalization,
\[
                        S\prec 3T .                                        \tag{124.1}
\]
Using \(Z=E A^2\), \(M=E A=T-bS\), the second conclusion is \(Z\prec3M\). Together these permit the inverse regression estimate
\[
 E[(1-q)h^2]\le E|\nabla h|^2+
 \frac{b}{1-3b} E[h^2\operatorname{tr}A^3+A(\nabla h,\nabla h)]          \tag{125.1}
\]
for any smooth even scalar \(h\). In particular \(1-Eq\le b E\operatorname{tr}A^3/(1-3b)\), with factor \(1/(1-3b)<1.241\). The bound involves no lower bound on the curvature norm and no singular derivative of \(1/q\).

The useful consequence for the normal-covariance method V36 is that for arbitrary scalar \(f\), \(S_f=E f\nu\nu^\top\),
\[
 b\operatorname{tr}(S_f T^{-1} S_f)\le3 b E f^2 .
\]
Indeed \(T^{-1}\preceq3S^{-1}\) and \(S_f S^{-1}S_f\preceq E f^2\nu\nu^\top\) by Schur. Ordinary symmetry of the body gives \(S\succ0\) since all normals occur on the compact smooth convex surface.


### Stability and regression inputs

All matrix orders here are Loewner orders. With outward \(A=d\nu\) extended by zero on \(\nu\), the weighted surface generator \(\mathscr D=\Delta_\Sigma-x^\top\cdot\nabla_\Sigma\) gives \(\mathscr D\nu=-q\nu,\ (\mathscr D+1)x=b\nu\). Thus \(T=M+bS\) by integration by parts, and is symmetric positive definite. Also \(Z=E q\nu\nu^\top\) by the same integration by parts. The even index form is \(Q(f,g)=-E f Lg\), \(L=\mathscr D+1+q\), and is nonnegative on even zero-mean scalars. All tests below are on the compact smooth boundary. In particular \(s>0\), for the nonnegative \(H=u-b\) satisfies \(\mathscr D H\le H\), and cannot vanish identically.

S2 in the required form is, for any smooth odd scalar \(\phi\) with \(m_\phi=E\phi\nu\),
\[
 E[|\nabla\phi|^2-\phi^2]+b\,m_\phi^\top T^{-1}m_\phi\ge0.             \tag{124.0}
\]
Indeed \(g=\phi-x^\top T^{-1}m_\phi\) (here \(x^\top\) as a row means the transpose of the ambient vector) has \(E g\nu=0\). The sum of \(Q(g\nu_i,g\nu_i)\) is \(E(|\nabla g|^2-g^2)\); expand using the drift of x. In particular (124.0) on the components of \(\nu\) gives \(Z\succeq S-bST^{-1}S\). S80 gives \((2+X)T\succeq b(I+2S)\): the uncentered summed form on the components of \(x_e\nu\) for \(x_e=x\cdot e\) is \(-b e^\top T e\), and \(E(1+q)x\nu^\top=2T-bS\) by the two drifts. Subtracting the mean gives
\[
 (2+X)T^2\succeq b[T+ST+TS].
\]
Conjugate by \(T^{-1}\) and invert the positive Sylvester map \(Y\mapsto(S+I/2)Y+Y(S+I/2)\) using the integral of \(e^{-t(S+I/2)}Y e^{-t(S+I/2)}\) over \(t>0\) to obtain the assertion. The other scalar input \(bU\le2\) follows from this estimate as in R27: \((n+2)b\le(3-Eq)U,\ Eq\ge(U-b)^2/d,\ d=n-1\). The radial drift gives \(U^2\le E|x|^2=d+bU\), so \(b\le U\le R\) for \(R-d/R=b\). On that interval \(3U-U(U-b)^2/d\) is increasing (derivative at R is \(b/R\)). Substitution yields \(R^2\le n+1\). This uses \(n\ge2\), guaranteed in the stated half setting.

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


### T124a. The same comparison for the second curvature tensor

For **any** unit vector \(e\), let \(m_e=E\nu_e^2\). From (124.1), \(m_e\le 3\alpha/(1-3b)\); from S80, \(C\alpha\ge b(1-Xm_e)\). Thus
\[
 \alpha\ge b(1-3b)/(2+X-6b).
\]
If \(v\ge3\alpha\) then \(v\ge v_0(X)\), and exactly the two last steps in T124 again give a contradiction. Hence
\[
                 E(q\nu\nu^\top)=EA^2\prec 3EA .                            \tag{124.5}
\]
Consequently for \(a,c\ge0\) not both zero and any scalar \(g\),
\[
 b\operatorname{tr}(S_g T^{-1} S_g)\le3b(a+c)\,E[g^2/(a+c q)].
\]
This follows by Schur with \(\sqrt{a+cq}\nu\), since \(aS+c EA^2\preceq3(a+c)T\). In fact, using \(EA^2\preceq3(T-bS)\) first gives the sharper bound \(aS+c EA^2\preceq3[c+(a-3bc)_+]T\). In particular this gives a normal price uniform on low curvature and quadratic in \(s^{-1}\) at large curvature.

### T125. Inverting the regression on each block

We now have \(M=T-bS\succ (1-3b)T\succ0\), and (124.5) gives \(M-bZ\succ (1-3b)M\succ0\). For any even smooth scalar h put \(Z_h=E qh\nu\nu^\top,\ N_h=E|\nabla h|^2\nu\nu^\top\). Use the two block matrices and the first projection
\[
 \mathcal F=\begin{pmatrix}S&S_h\\S_h&S_{h^2}\end{pmatrix},\qquad
 \mathcal D=\begin{pmatrix}Z&Z_h\\Z_h&Z_{h^2}+N_h\end{pmatrix},\qquad
 \Pi=(I\ \ 0).
\]
Taking \(\phi=\nu\cdot(y+h z)\) for arbitrary constant vectors \(y,z\) in (124.0) yields
\[
 \mathcal D\succeq \mathcal F-
 b\mathcal F\Pi^\top (M+b\Pi\mathcal F\Pi^\top)^{-1}\Pi\mathcal F .
\]
Indeed \(E|\nabla(\nu\cdot(y+h z))|^2=E[q(\nu\cdot(y+h z))^2+(\nu\cdot z)^2|\nabla h|^2]\) by \(\mathscr D\nu=-q\nu\) and integration by parts, and \(M+b\Pi\mathcal F\Pi^\top=T\).

Invert this matrix inequality **without simultaneous diagonalization**. Set \(V=(\sqrt b)M^{-1/2}\Pi\) and \(\mathcal C=\mathcal F-\mathcal F V^\top(I+V\mathcal F V^\top)^{-1}V\mathcal F\). This matrix is positive semidefinite by Schur (or square root factorization), and \(\mathcal C\preceq\mathcal D\). Since \(V\mathcal D V^\top\prec I\), the map
\[
 F(Y)=Y+YV^\top(I-V Y V^\top)^{-1} V Y
\]
is order-preserving on the interval \(0\preceq Y\preceq\mathcal D\). For positive definite Y this is \((Y^{-1}-V^\top V)^{-1}\), and continuity on the indicated domain gives the semidefinite case by adding the same \(\epsilon I\) to both arguments before comparing. The same calculation gives \(F(\mathcal C)=\mathcal F\), by continuity again if \(\mathcal F\) is singular. Hence
\[
 \mathcal F\preceq\mathcal D+b\mathcal D\Pi^\top (M-bZ)^{-1}\Pi\mathcal D.
\]
In particular the upper block yields
\[
  E(1-q)\nu\nu^\top\preceq bZ(M-bZ)^{-1}Z
           \preceq \frac{b}{1-3b}E A^3                                       \tag{125.2}
\]
by matrix Cauchy \(Z M^{-1}Z\preceq E A^3\) from the Gram pair \(A^{3/2},A^{1/2}\). The lower block gives
\[
 S_{h^2}-Z_{h^2}\preceq N_h+bZ_h(M-bZ)^{-1}Z_h.
\]
To take its trace, observe that \(Z_h=E[h A^2+\nu\otimes A\nabla h]\) by integrating \(-h\nu_i\mathscr D\nu_j\). In particular this nonsymmetric integrand has symmetric mean. With \(\mathcal B=hA^{3/2}+\nu\otimes A^{1/2}\nabla h\), one has \(E\mathcal B A^{1/2}=Z_h\), hence
\[
 \operatorname{tr}(Z_h M^{-1}Z_h)\le E\|\mathcal B\|_F^2
   =E[h^2\operatorname{tr}A^3+A(\nabla h,\nabla h)]
\]
by the same Gram comparison, the cross term vanishing by \(A\nu=0\). This proves (125.1). Taking \(h=1\) is consistent with the trace of (125.2).

Only (124.0), the smooth ordinary geometric setting, \(M\succ0\), and a bound \(Z\preceq c_* M\) with \(b c_*<1\) are needed for this last inversion step, with \(1-3b\) replaced by \(1-c_* b\). Neither (125.1) nor (125.2) alone settles the half profile: they leave a variance and spectral-concentration cost in the paired normal comparison.
