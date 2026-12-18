# G172. Coupling the maximizing direction to the lower-pressure aperture

Let all hypotheses be those of V130, R161 and T149: a hypothetical positive paired-hazard maximizing contact with \(.15\le b\le .20\), its smooth compact convex essential stationary core and the indicated stability and moment bounds. Use G171's L as the matrix, \(y_0=a/b,\ \ell^2=da^2\), \(L_0=\Lambda/b^2\), and suppose \(L_0>0\). The scalar \(T,\ k,\ H_*,\ v=\operatorname{Var}s/b^2\) have their V130 meanings.

Put \(\rho=.437 b,\ t=\operatorname{tr}(LDL^\top)/\rho=1+r^2,\ r\ge0\). For \(0\le r\le.5\), set
\[
 Y=\min(1,1.187-T,1-T/2.05),\qquad
 w=\sqrt{Y/.437-.0225(1+1.949/.437)Y^2-1.33}.
\]
Then either row applies:
\[
\boxed{\begin{aligned}
 T+.499\sqrt{tL_0}&\le.384+.337L_0+.469\,r w+.051r^2,\\
 T+.356\sqrt{tL_0}&\le.330+.317L_0+.354\,r w+.030r^2 .
\end{aligned}}                                                     \tag{172.1}
\]
For instance at the limiting endpoint \(r=0\) the inequalities give \(T<.28\), and \(T\ge.26\) there implies \(L_0<.45T\). The actual floor in V130 is strict, so these examples describe the limiting scalar aperture, **not** attainment at \(r=0\). No profile sign is asserted.

## 1. Initial projection

By V130 use \(\zeta<1.174 b,\ .5\le y_0\le Y,\ T<.38,\ L_0\le1.174T,\ H_*<.586,\ h<.636,\ v<.525,\ m>.963,\ Q>.949,\ \mathcal Y<2.07\). Thus
\[
 z=\|Z\|_{\rm op}<.238,\quad Z\prec .73 M,\quad
 S\preceq Z/.854,\quad Z\preceq .855D .
\]
Also \(\Delta\ge.92,\ d_+=\|D\|_{\rm op}\le\sqrt{.238}-.15\cdot.238<.453\) since \(M^2\preceq Z\). By T149, \(c\le b\sqrt{.437t\cdot1.174/.854}\), so \(bc\le .03101\sqrt t\). Write \(\mu=Esx\); then \(0\le\mu\le1.44b\) by Cauchy. Also for \(l=\nu^\top L\nu\),
\[
 a|El-c|\le a b \sqrt{h E(1+s)l^2}<.0148 .
\]
Indeed \(El-c=E(1-q)l\), \(E(1+s)l^2\le(.854^{-1}+.854^{-1/2}) .855\rho t\), and \(t\le1.25\).

We will only need a coarse \(R=\operatorname{Var}(L:A)\). In G170 §3 recenter at \(t_0=\sqrt{1-B}\) as in V130, using \(s^3\le1.25 t_0 q+(s-t_0)^2(s+t_0)\). There \(Esx^2/m\le b^2(\mathcal Y+\sqrt{h\mathcal Y})/m<.135\). With \(N=Eq|W-C|^2\) in G171, this gives
\[
 N/b^2\le (2.611 k+.627 H_*)/1.75\le 1.493 T+.39 L_0
\]
by \(H_*\le L_0+\sqrt{L_0(T-k)/.96}\) and completing the square. In particular \(N<.02966\). In (171.2)–(171.4) use the second estimate for \(|LMZ^{1/2}|\), with \(r_*<.25755,\ b\sigma\le.04/.92\). The result is
\[
 \sqrt R\le.186+.064\sqrt{1+6.19r^2}+.0265\sqrt{1+r^2},
 \qquad R\le.077+.121 r^2 .                                   \tag{172.2}
\]
For the first inequality the coefficients before rounding are bounded by
\[
 1.0113\cdot1.065\sqrt{.02966},\quad
 C_0 (1+.04/.92)\cdot.0874,\quad
 .03101(C_0+.2\sqrt{.525}/.963),\qquad C_0=1.0113\sqrt{.238}/(.963-.25755).
\]
For the second, the square of the first right side is concave in \(r^2\) by concavity of geometric means; use the tangent at zero.

## 2. A common Young parameter

Apply (171.1) divided by b. Write \(\mathcal E=.62k-EG/b^2\), so (161.1) reads
\[
 j\le.477k+2.575\mathcal E+.258H_*+1.16(T-k).
\]
For parameters \((\eta,P,P')=(3.10,2.70,.42)\) or \((4,3.30,.50)\), the two products on the right are bounded by
\[
 P(.62k-\mathcal E)
 +\frac{1+2\eta[(a+b)c+.0148-a\operatorname{tr}L]+\eta^2V_A}{4P},
 \quad
 P'j+\frac{\eta^2b^2L_0+2R/3}{4P'}.
\]
The coefficient of \(\mathcal E\) is negative. Since
\[
 -a\operatorname{tr}L\le r\sqrt{y_0\Delta/.437-\ell^2-a^2}
            \le r\sqrt{w^2+1.33-\ell^2}
\]
by T149 and \(Q>.949\), and \(w>.62,\ \ell^2\le1.33,\ \eta w\ge r\), the trace and \(V_A\) terms satisfy
\[
 -2\eta a\operatorname{tr}L+\eta^2 V_A
 \le 2\eta r w+\eta^2(.37-.0566 L_0).
\]
Indeed maximize the sum in \(\ell^2\), and use \(y_0\le1-L_0/(1.174\cdot2.05)\le1-.415L_0\) with \(1-1.415L_0>0\).

Move the c term to the left. Using the lower bound in G171 §3 gives
\[
 [1-b\mu-\eta b(a+b)/(2P)]c/b
 \ \ge g\sqrt{tL_0},\qquad
 g=\frac{1-.04(1.44+.75\eta/P)}{\sqrt{1-.02\cdot1.949}}\sqrt{.437}.
\]
Here replace \(\Delta\) by \(1-1.949 b^2 y_0\); the quotient after bounding \(\mu\) decreases with b and increases with \(y_0\) on the indicated rectangle, immediately by differentiation.

Finally let \(C=.62P+.477P',\ A=\eta-C>0\). Completing in \(\sqrt{T-k}\) using the bound on \(H_*\), and then using (172.2), gives
\[
 A T+g\sqrt{tL_0}
 \le \frac{1+2\eta(.0148+r w)+.37\eta^2}{4P}
 +\left(\frac{1}{6P'}+\frac{1.44}{4\eta}\right)(.077+.121 r^2)
 +\left[.258P'+\frac{(.258P')^2}{3.84(C-1.16P')}
       +.04\eta+\frac{.04\eta^2}{4P'}-\frac{.0566\eta^2}{4P}\right] L_0 .
\]
Division by A and outward rounding give (172.1). For the examples at \(r=0\), V130 (130.1) gives \(T\le.273+.24L_0\). Thus if \(T\ge.28\), then \(.029\le L_0\le.447\), and the second row gives \(T<.279\) by convexity in \(L_0\) and its endpoint values. If \(T\ge.26,\ L_0\ge.45 T\), similarly \(.117\le L_0\le.447\), and the first row gives \(T<.253\).