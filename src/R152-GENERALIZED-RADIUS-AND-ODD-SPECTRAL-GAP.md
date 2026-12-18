# R152. A quantitative angular loophole for small pressures

Return to R138–145 notation, n≥3, ordinary stable smooth compact strictly convex nonround core. Use \(\Sigma=E xx^\top=I-M+bT,\ M=E\nu\nu^\top,\ T=E x\nu^\top,\ N=E q\nu\nu^\top,\ S=N-M+bMT^{-1}M,\ U=Eu\). Let \(l,W_*\) be the **actual** least and greatest generalized eigenvalues of the pair \((T,M)\), and \(\sigma>0\) any certified gap in R144.1, e.g. \(\sigma_*\). Set
\[
 \epsilon=1-m_1-m_2,\quad \mu=1-m_1,\quad
 L_0=2(1+\epsilon^{-1})+\frac8\mu(2+\epsilon^{-1}),\qquad
 \Xi=\operatorname{tr}MT^{-1}M-1/U .
\]
Then \(\Xi>0\) and
\[
 \boxed{\quad b\ge
 \frac{2\operatorname{Var}u+Q(u-U)}{U^2\Xi}
 +\frac{\sigma}{(\sqrt{L_0(1+\sigma)W_*}+1/\sqrt l)^2}.\quad}           \tag{152.1}
\]
The letter \(Q\) denotes the ordinary second variation, \(Q(u-U)=E[|\nabla u|^2-(1+q)(u-U)^2]\). The first term is strictly positive on the nonround core. Thus simultaneous bounds on normal escape and the next odd spectral gap force a generalized extreme radius \(W_*\) or \(1/l\) of order \(1/b\) as \(b\to0\). The escape bound alone does not imply a uniform odd gap.

**Regression and ordinary stability.** Write
\[
 B=MT^{-1},\qquad C=T\Sigma^{-1},\qquad R=M-CT,\qquad
 D=E|A-C\Pi|^2 .
\]
By \(Q(u-U)=(1-Eq)U^2-bU-2\operatorname{Var}u\),
\[
 \operatorname{tr}S=b\Xi-(2\operatorname{Var}u+Q(u-U))/U^2.
\]
Thus \(\Xi>0\) follows by R138. Also \(R=E(\nu-Cx)(\nu-Cx)^\top\succeq0\) and \(\operatorname{tr}R\le\operatorname{tr}S/\sigma\) by R145. For the odd quadratic form \(\mathcal H(f)=E(|\nabla f|^2-f^2)\), the block on \(\nu-Bx\) has trace \(\operatorname{tr}S\) and is orthogonal to x, by \(D_\gamma x=-x+b\nu\) and the definition of B. Since the block on x is \(-bT\),
\[
 D=\operatorname{tr}R+\operatorname{tr}S-b\operatorname{tr}(B-C)T(B-C)^\top
 \le (1+1/\sigma)\operatorname{tr}S .                               \tag{152.2}
\]
No stability after adding a line is used.

**Skew and normal slots.** Left and right multiplication need not agree. Put \(P=I-M\) and denote by \(K_+=E|\Pi C\nu|^2,\ K_-=E|\Pi C^\top\nu|^2\). The normal row of \(A-C\Pi\) gives \(K_-\le D\). The remaining tangent block, by symmetry of A, gives
\[
 2\sum_{i<j}(1-m_i-m_j)(C_{ij}-C_{ji})^2
     = E|\Pi(C-C^\top)\Pi|^2\le4(D-K_-)
\]
in any M eigenbasis. Since \(bC=I-P\Sigma^{-1}\), the off-diagonal identity
\[
 K_+-K_-=\sum_{i<j}(m_i-m_j)(C_{ji}^2-C_{ij}^2)
         =\sum_{i<j}(2-m_i-m_j)(C_{ij}-C_{ji})^2
\]
follows by substitution. Therefore \(K_++K_-\le2(1+1/\epsilon)D\).

Let \(f=\nu^\top C\nu,\ \theta=E f,\ g=\Pi(C+C^\top)\nu\). Then \(E|g|^2\le4(1+\epsilon^{-1})D,\ |g|^2\le4|C|^2\) pointwise, with Frobenius norm on matrices. Since \(\Sigma\succeq\mu I\) and \(C\Sigma C^\top\preceq M\), \(|C|^2\le1/\mu\). Even stability of the centered f gives
\[
 \operatorname{Var} f\le E|Ag|^2
 \le 2|C|^2 E|g|^2+2 E(|A-C\Pi|^2|g|^2)
 \le \frac8\mu(2+\epsilon^{-1})D .
\]
Consequently \(E|(C-\theta I)\nu|^2=K_++\operatorname{Var} f\le L_0 D\). If M and T commute, one may replace \(L_0\) by \(1+16/\mu\) since \(K_+=K_-\).

Finally \(B-C=RT^{-1}\) and \(0\preceq R\preceq M\preceq T/l\). Hence
\[
 \begin{split}
 \sqrt{\Xi}
 &=\min_a |(B-aI)T^{1/2}|\\
 &\le\sqrt{\operatorname{tr}(R T^{-1} R)}
      +\sqrt{W_* E|(C-\theta I)\nu|^2}
 \le\sqrt{\operatorname{tr}R/l}+\sqrt{W_* L_0 D} .
 \end{split}
\]
Inserting (152.2) and the R145 bound proves (152.1). At half with \(\mathcal P\le1/\sqrt\pi\) R151 supplies a positive universal bound for \(\epsilon,\mu\); the constants here are intentionally conservative. Neither reciprocal or upper extreme is yet excluded at the required scale.
**Finite-half reading.** In the narrower genuine finite dimension-free half-winner setting, [T124](T124-125-INVERSE-NORMAL-REGRESSION.md) gives \(1/l<3\), and [R151](R151-NORMAL-COVARIANCE-ESCAPE-FROM-A-PLANE.md) gives \(\epsilon>.00086\). In this case (152.1) entails
\[
 W_*\ge\frac{(\sqrt{\sigma/b}-\sqrt3)_+^2}{L_0(1+\sigma)} .
\]
There is no inferred rank-uniform lower bound on the odd gap \(\sigma\), and thus no general nonattainment inference.
