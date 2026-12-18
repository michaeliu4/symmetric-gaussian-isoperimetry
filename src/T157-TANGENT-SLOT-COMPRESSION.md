# T157. Tangent-slot compression and a centered angular rank envelope

This is a structural refinement of V108/V118, not a pressure extension by itself. Assume a smooth compact convex essential factor in the T133/V117 setting at \(b>0\). Let \(A=d\nu\), \(u=\langle{\bf x},\nu\rangle\), \(\operatorname{tr}A=u-b\), \(\Pi=I-\nu\nu^\top\) of rank d, \(s=|A|>0,\ q=s^2,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3\). E is Gaussian perimeter average. Write
\[
 M=EA,\quad S=E\nu\nu^\top,\quad P=I-S,\quad Z=EA^2,\quad
 a=1/Eu,\ y=a/b,\ B=ab,\ Q=Eq,\ \Lambda=1-B-Q,\quad
 V_A=E|A-a\Pi|^2=d a^2-1+B-\Lambda .
\]
Suppose \(M\succeq gbI,\ 0<g\le y\); then \(P\succ0\), since \(\Pi v=0\) a.e. would imply \(Mv=0\). Let \(W=E\operatorname{tr}\varphi(A)\), \(\varphi(t)=t(t-a)^2/(1+t)\). Use Hilbert–Schmidt norm unless marked op.

### 1. Compression

Let R be the symmetric solution of \(PR+RP=2M\), the unique minimizer over symmetric matrices of \(E|A-\Pi R|^2\). Existence and the minimum identity follow by expanding the quadratic and diagonalizing P. Put
\[
 V_* = E|A-\Pi R|^2=Q-\operatorname{tr}(MR).
\]
For each orthonormal eigenvector \(e_i\) of R denote \(h_i=P_{ii}>0\). Then its eigenvalue \(m_i=M_{ii}/h_i\ge gb\). Consider the positive tangent spectral law of A in direction \(e_i\): weight a tangent eigenvalue \(\kappa_j\) by \(E|e_i\cdot e_j(A)|^2\) in the sense of integrating the squared directional coordinates against the corresponding spectral measures, using every tangent slot (including zero tangent curvatures) but **not** the normal slot. Total weight is \(h_i\), mean \(m_i\) after normalization, and unnormalized variance \(V_i=E|(A-m_i\Pi)e_i|^2\). Thus
\[
 \sum h_i=d,\quad a\sum h_i m_i=1-B,\quad \sum V_i=V_*,\quad
 \sum h_i m_i^2=Q-V_*.
\]
This scalar-basis form, suggested by Variations, avoids all noncommuting correction terms: in fact any fixed orthonormal basis works using conditional means \(M_{ii}/P_{ii}\), and the Sylvester basis minimizes the sum of variances. The tangent quotient identity
\[
 \varphi(t)-\varphi(m)-\varphi'(m)(t-m)
  =(t-m)^2\left[1-\frac{(1+a)^2}{(1+m)^2(1+t)}\right]
\]
therefore gives
\[
 \sum h_i\varphi(m_i)\le W+\delta V_*,\qquad
 \delta=(1+a)^2/(1+gb)^2-1 .
 \tag{157.1}
\]
Here the ambient function \(\varphi(0)=0\) ensures no normal charge on the left of the original trace inequality.

### 2. Tangency need not be at the midpoint

Let \(r_0=1-y/g,\ \tau=1+a,\ w\in\mathbb R\), and set
\[
 e=(1/g+b)(1-w)^2,\quad
 \beta=-2r_0 w-(\tau-r_0)w^2,\quad
 \epsilon=-r_0\tau w^2 .
\]
The V108 Hermite identity at arbitrary tangent is, for \(r=1-a/t\) and \(t\ge gb\),
\[
 e\,\frac{\varphi(t)}{bt^2}-(r^2+\beta r-\epsilon)
       =\frac{(r-r_0)(r-\tau w)^2}{\tau-r}\ge0 .
\]
Weight by \(h_i m_i^2\) and sum at the \(m_i\). Since \(\sum h_i m_i^2r_i=-(\Lambda+V_*)\), this gives
\[
 \boxed{\
 V_A\le V_*+\epsilon(1-B)+(\beta-\epsilon)(\Lambda+V_*)
              +e(W+\delta V_*)/b .\ }
 \tag{157.2}
\]
Equivalently \(d a^2\le1-B+\Lambda+V_A\). For \(w=1/2\) this has \(1+\beta-\epsilon=(1+2 y/g-by^2/g)/4\), as in V118, but the ambient-normal loss is absent. On \(0\le w\le1/\tau\) we have \(1+\beta-\epsilon\ge0\) by endpoint concavity, so \(V_*\) can simply be replaced by an upper bound. For exact optimization with the true inputs set \(D=\Lambda+V_*,\ C_1=(1/g+b)(W+\delta V_*)/b\). The right side is
\[
 V_*+C_1-2(C_1+r_0D)w+
 [C_1-(\tau-r_0)D-r_0\tau(1-B-D)]w^2.
\]
This quadratic is bounded below for all real w by (157.2), so if its leading coefficient vanishes so must its linear coefficient.

### 3. Controlling only the residual in the tangent slots

Write \(m=Es,\ W_0=\alpha+x\nu\nu^\top,\ C=E(sW_0)/m\), and
\[
 N=E q|W_0-C|^2/b^2,\quad
 v=\operatorname{Var}(s)/b^2,\quad N_x=Eq(x-\mu)^2/b^2,
 \quad \mu\ge0.
\]
In particular \(\operatorname{tr}V_*\) in a matrix residual convention denotes just the scalar \(V_*\) here. Choosing \(mC\) in place of R immediately bounds \(V_*\) by \(\operatorname{Var}(sW_0)\). A refinement controlling the mixed radial-angular cost is
\[
 \boxed{\
 V_*/b^2\le N+(1+\mu^2)v+
       \sqrt{v\left[\Omega N+
              \frac{\Omega R_0}{\Omega-R_0}N_x\right]},
 \quad \Omega=1+|C|^2+2\mu^2,\quad R_0=(\|C\|_{\rm op}+\mu)^2 .\ }
 \tag{157.3}
\]
Indeed with \(U_1=|\alpha-\Pi C|^2,\ D_1=|C\nu|^2,\ U_2=|(xI-C)\nu|^2\), one has \(U_1+U_2=|W_0-C|^2\) and
\[
 E|A-m\Pi C|^2=E[q U_1+(s-m)^2+s(s-m)(D_1-U_1)-(s-m)^2D_1].
\]
This is an averaged identity, using \(E(s-m)=0\). Use \(E s(s-m)=b^2v\) to subtract \(\mu^2\) inside the mixed term. Since \(\alpha:C\ge0\), \(U_1\le1+|C|^2-D_1\), and, writing \(r=\|C\|_{\rm op}\), \(\Omega-R_0=1+|C|^2-2r^2+(r-\mu)^2\ge1-r^2+(r-\mu)^2\) since \(|C|^2\ge r^2\). Here \(r\le1\) by \(0\preceq W_0\preceq I\), and equality in the lower bound giving zero is impossible: it would require \(r=1, |C|^2=1\), contradicting \(C\succeq M/m\succ0\) in ambient dimension at least two. Alternatively use larger constant values \(\Omega_+,R_+\) **before** the following weighted Cauchy step, provided \(\Omega_+>R_+\); no monotonicity of the quotient in \(\Omega\) is required. Thus
\[
 (D_1-\mu^2-U_1)^2
 \le\Omega U_1+(D_1-\mu^2)^2
 \le \Omega(U_1+U_2)+\frac{\Omega R_0}{\Omega-R_0}(x-\mu)^2 .
\]
The last step uses \(|\sqrt{D_1}-\mu|\le \sqrt{U_2}+|x-\mu|\) and weighted Cauchy. Ordinary Cauchy against \(s-m\) proves (157.3). Choices \(\mu=Eqx/Q\) and \(0\) are both legitimate. Direct upper inputs are
\[
 |C|^2\le1+Esx^2/m,\qquad
 \|C\|_{\rm op}\le(\sqrt{\|Z\|_{\rm op}}+
                 \sqrt{Eqx^2\,\|S\|_{\rm op}})/m
\]
by Jensen and Cauchy. A stronger direct operator estimate (Variations) is
\[
 \|C\|_{\mathrm{op}}\le\sqrt{\|Z\|_{\mathrm{op}}+Eqx^2}/m ,
\]
since in each unit direction e, \(m C_{ee}\le\sqrt{Z_{ee}(1-S_{ee})}+\sqrt{Eqx^2\,S_{ee}}\) using \(A\Pi=A\) and then Cauchy on the pair.

Use in conjunction with e.g. V119's \(v\) or the root sphere-centered variant \(v\le(\sqrt{(T-k)/(1-B)}+m\sqrt L)^2/2\); no positive lower bound for T is required. No assertion of a new numerical pressure interval is made.