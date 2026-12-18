# R258-weak-gradient. Localizing the shear on the weak axes

**Scope.** Use G302, G304 and S-OPTION-17 notation and hypotheses at pressure \(0<b\le.18\). Assume
\[
 D\le.24,\quad\kappa=c/\epsilon\le1.10,\quad
 \gamma\le.604,\quad\lambda\le.31,\quad y\ge.80,
 \qquad\|U\|\le a+.144,\quad K=1.118\ge\|\Sigma^{-1}\| .
\]
These hold after S-OPTION-17 A; this is a conditional gradient estimate, not an exclusion. As usual \(\epsilon=b^2D,\ S=\Sigma^{1/2},\ J=NF^{-1},\ G=J-aI,\ J_0=S^{-1}C_0S^{-1},\ C_0=N-F\Sigma^{-1}F\). We use the **untilted**, symmetric direction
\[
 \ell=(aI-U)_+,\quad H=-S^{-1}\ell S^{-1},\quad F_H=\nu^\top H\nu .
\]
Let \(g=.495,\ r=I[(u-gb)(u-a)^2]/(bD),\ r_-\) its weak part \(u<a\), as in (302.1). We have
\[
 \boxed{\quad W_H=\|\nabla F_H\|_2/\sqrt D<.045+.25r+.10D.\quad} \tag{258.1}
\]

## 1. Prices in the shear

We have \(U\succeq gb I,\ \|\Sigma\|<1.009,\ b\|F^{-1}\|\le2.036,\ c/D\le e=.03564\), \(r\le\gamma-g+(2-g)e<.164\), \(0\le r_-\le r-.41D\) by S-OPTION-16 and G302. Put \(A_*=1+Ke(.24)<1.010\). Restricted to the weak subspace \(\Sigma^{-1}=I-bU+U^2+J_0\preceq A_*I\), so
\[
 \|H\|\le(1-g)bA_*<.092,\qquad \mathrm{tr}\,\psi(U)\le A_* I(\psi)
\]
for nonnegative weakly supported \(\psi\). For the trace, each weak diagonal entry of \(\Sigma\) is at least \(1/A_*\).

G304 can use \(\mathbf B_H=(H\nu,F_H)\). The two linear prices from its pairing with \(\mathbf A\) in place of \(\mathcal N,\gamma\) are
\(\mathcal N_H=H:GN/D,\ \gamma_H=H:(N-aF)/(bD)\), not \(E F_H/(bD)\); the normal price is \(w_H=-H:\mathcal R/(bD)\). This follows directly from the G304 proof by linearity: the projection there is \(bH:GN+B(1-c_s B)EF_H\). In particular
\[
 \begin{split}
 \mathcal N_H-b^2\gamma_H/2
 &\le b^2[1.010 r_-+.26K(c/D)],\\
 w_H&\ge w-b^2(.0047+.317D)(\gamma-\lambda).
 \end{split}                                                       \tag{258.2}
\]
Indeed the first left side times D is exactly
\[
 \operatorname{tr}[\ell^2 U(U-b/2)+\ell(a+b/2-2U)J_0-\ell J_0 U^{-1}J_0].
\]
Use \(U\le b\) on the weak subspace, \(g\le1/2\), and \(\operatorname{tr}J_0\le Kc\). The second is G302.4 with \(s_1-1\le.00817\), \(K(.00817)(1-g)<.0047\) and
\(K^2(1.009)^2(1.10)(.18)(.144)+2.036(1.10)/8<.317\).
Note the \(\mathbf D\) pairing in G304 still uses \(\nu^\top G\nu\), not \(F_H\).

## 2. A mean paid by *both* sides of the spectral law

We claim
\[
 \frac{E F_H^2}D\le .65 W_H^2+.00015+.030r+.0007D.
 \tag{258.3}
\]
The point is to avoid an artificial constant in the mean. Writing \(h=(u-a)_+\), one has \(I(u\ell)=c+I(uh)\) since \(I(u^2)=1-c,\ I(u)=1/a\). Hence
\[
 I(u^2\ell)=gbc+gb I(uh)+I[u(u-gb)\ell]\le gbc+b\sqrt{.804 Dr}.
\]
Indeed Cauchy with the common measure of r bounds the square of the last two positive terms by \(bDr\) times
\[
 I\left[\frac{g^2b^2 u^2}{u-gb}{\bf1}_{u>a}
             +u^2(u-gb){\bf1}_{u<a}\right]
 \le b\max\{g^2/(y-g),y-g\}
 \le .804b .
\]
Here the high and low parts spend **disjoint** fractions of \(I(u)=1/a\).
Since \(-EF_H=\operatorname{tr}\ell(U^2+J_0)\), this yields
\[
 |E F_H|/\sqrt D
 \le b[A_*(\sqrt{.804r}+ge\sqrt D)+(1-g)Ke\sqrt D].
\]
Its square is below \(.030 r+.0007D\) by Young with .11. For \(\sigma^2=\operatorname{Var}(F_H)/D\), G304 §3 gives
\((2-.0324-.24)\sigma^2\le W_H^2+2(.092)\sqrt{.31(.0324)/2}\,\sigma\):
the oscillation is at most .092 since H is nonpositive. Completing yields (258.3).

## 3. Different centers for the tangential error and the predictor

Set \(L_0=M(I-N)^{-1}=SUS^{-1}-bC_0(I-N)^{-1}\), \(\Pi=I-\nu\nu^\top\), and \(\eta=(.202Dr)^{1/3}\). By the top cubic \(\|U\|\le a+\eta\). Write \(n=\|N\|\le1.009(.324)^2+e(.24)<.117\). Hence
\[
 \|\Pi L_0\nu\|\le (.094+.015D+\eta)/2 .
\]
In fact center at the midpoint of \([gb,a+\eta]\); the R254 commutator cost is at most \(1.009K(.324)c/4\), and the last summand in \(L_0\) costs \(bc/(1-n)\). Twice the sum is below \(.022D\le.0029+.015D\).

For \(A=d\nu\), retain
\[
 \nabla F_H=2\Pi(A-L_0\Pi)H\nu+2\Pi L_0 H\nu-2F_H\Pi L_0\nu .
\]
The first term divided by \(\sqrt D\) costs at most
\((1-g)bA_*\, b\sqrt{1.10+.604}<.0216\)
in \(L^2\), by centering H at the midpoint and using R246.2. For the second term write \(R_0=I-bU+U^2\). The main operator in \(L_0H\), up to sign, is \(S U R_0\ell S^{-1}\), since \(\Sigma^{-1}=R_0+J_0\). Its squared norm on \(\nu\), averaged and multiplied by \(4/D\), is at most
\[
 4(1.009)b^4\{A_*[g^4+(1+g)(1+g^2)r_-]+Ke/16\}
 \le(.0184+.15r_-)^2 .
\]
Indeed use \(S^{-1}NS^{-1}=U^2+J_0,\ R_0\le1\) on the weak band,
\(u^4\le(gb)^4+b^3(1+g)(1+g^2)(u-gb)\) there, and \(u^2\ell^2\le b^4/16\). The last comparison follows by completing a square.
Moreover
\[
 T_*^2:= E|\ell S^{-1}\nu|^2/D
 \le b^2\{A_*[g^2+(1+g)r_-]+(1-g)^2Ke\}
\]
by the quadratic chord on the same band. Thus the two errors in the second term together cost at most
\(2[\sqrt{1.009}(.324)Kc+bc\sqrt{A_*}/(1-n)]T_*<.006D\).
Combining these three estimates gives
\[
 W_H\le.040+.006D+.15(r-.41D)
 +(.094+.015D+\eta)\sqrt{.65W_H^2+.00015+.030r+.0007D}.
 \tag{258.4}
\]
The right-to-left ratio decreases in \(W_H>0\). At \(W_H=.045+.25r+.10D\) the square root is bounded by
\(V=.0425+.392r+.085D\), by squaring (the D-terms of the difference are positive and the constant quadratic in r has negative discriminant). Use
\[
 \eta V\le .125 D+.490\sqrt{r V^3}
             \le .125D+.245(rV+V^2)
\]
by optimizing in D with V fixed. The resulting right side of (258.4) minus \(W_H\) is separately convex in \(D,r\); at the four corners of \([0,.24]\times[0,.164]\) it is less than \(-.00056,-.0042,-.0052,-.0072\), respectively in lexicographic order up to rounding downward of the margins. This proves (258.1).