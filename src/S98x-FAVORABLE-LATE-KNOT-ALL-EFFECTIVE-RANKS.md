# S98x. A linear relative shell with no ambient-ratio assumption at ordinary favorable late knots

Use S98v notation except that \(W=E|x-R\nu|^2\), \(R-d/R=b\), and here we reserve \(C\) for a different deterministic matrix. On a smooth compact convex centrally symmetric ordinarily volume-stable core, \(H=u-b\), assume
\[
 0<b\le10^{-14},\qquad .99\le b\sqrt d\le2,\qquad
 \zeta:=E\operatorname{tr}A^3\le8b,\quad
 1-Q\le10b^2,\quad E(s-1)^2(s+1)\le18b^2,                    \tag{x.1}
\]
where \(Q=Eq,\ s=\sqrt q=|A|\). Then
\[
 W/R^2\le 5\cdot10^{10} b,\qquad
 \zeta\le d^{-1/2}+2\cdot10^{11} b^2.                        \tag{x.2}
\]
For the application below, (x.1) follows from T129 §4, B053, R27 and the maximizing-knot inequalities; the auxiliary stationary theorem uses no profile information in its own proof. We will **separately prove** the pressure matching needed to use S98v at those knots. The new feature is the normal extension \(A+\alpha\nu\nu^\top\), with a clipped version of \(\alpha=\operatorname{tr}A^3/q\), not the zero extension. Its ambient variance is charged to the same small deficit as the intrinsic curvature energy, even at a sphere.

## 1. Relative costs

Write \(U=Eu,\ m=Es,\ \Lambda=1-Q-b/U\), and
\[
 K=|\nabla A|^2-|\nabla s|^2,\qquad
 \Delta=b(\zeta-m^2/U),\qquad
 G=\operatorname{tr}A^4-(\operatorname{tr}A^3)^2/q .
\]
All gradient norms on A are intrinsic unless indicated otherwise. By R27, \(U\ge b(d+1)/(3-Q)>.49\sqrt d\), while \(U\le R\) by \(E|x|^2=d+bU\). We use the R144 even positive form \({\cal P}\), and T23. The intrinsic Simons equation gives
\[
 EG\le EK,\qquad
 0\le 2 E(s-mu/U)^2\le{\cal P}(s)=\Delta-EK,\qquad \Delta\le 8b^2.
\]
Here and below all ratio terms at zero curvature use the zero convention; \(s=0\) has \(\nabla A=0\) a.e. there. In fact on this compact positive-pressure convex body \(H>0\) by the strong minimum principle using \(\mathscr D H=(1-q)H-b q\), since a farthest pole has positive curvature. Thus the ratios are smooth except for clipping.

For clarity the T41 estimates with constants are
\[
 \operatorname{sd}(u)\le 2.4\sqrt{d\Delta},\quad
 \operatorname{sd}(s)\le 7\sqrt\Delta,\quad
 \Lambda\le61\Delta,\quad Y:=Es^3-m^3\le150\Delta.                 \tag{x.3}
\]
Indeed for \(z=(H-s)/\sqrt d\) one has \(|\nabla z|\le (1+\sqrt{3/2})\sqrt K\). The derivative of \(A/s\) has squared norm \(K/q\); take its trace multiplied by \(s/\sqrt d\), and use \(H-s\le\sqrt{d(q-\kappa_{\max}^2)}\) with \((q-\kappa_{\max}^2)|\nabla s|^2\le(3/2)q K\) by the symmetric Codazzi slot bound in V10. Hence \(E(1+q)(z-Ez)^2\le 5\Delta\) by stability. Combining this with \(\|s-mu/U\|_2\le\sqrt{\Delta/2}\) yields the first two estimates. For the others, from \(\mathscr D u=(1-q)u-b\) and the same z estimate,
\[
 \Lambda=\operatorname{Cov}(u,q)/U\le
 (\sqrt d/U)\sqrt{5\Delta}\sqrt2\,\operatorname{sd}(s)+Y/U
 \le60\Delta+Y/U,
\]
using \((s+m)^2\le2(1+q)\), \(0\le\operatorname{Cov}(s,q)\le Y\). Polarizing \({\cal P}(s,1)\) gives \(Y\le \Lambda+49\Delta+\sqrt{\Lambda\Delta}\), proving (x.3).

On \(\mathcal B=\{s\le2,\ u\ge.3\sqrt d\}\) we have \(H\ge.29\sqrt d\); elsewhere
\[
 E[1+s^3;\mathcal B^c]\le5000\Delta .
\]
Indeed the upper s tail costs \(E[s^3;s>2]\le4Y\), and the lower u tail has probability at most \(2.4^2\Delta/(.49-.30)^2\). On \(\mathcal B\), put \(\theta=\operatorname{tr} A^3/q\); tracing \(A^2-\theta A\) gives
\[
 |\theta H-q|\le\sqrt{dG},\quad \theta\le40b+5\sqrt G,\quad
 E[\operatorname{tr}A^4;\mathcal B]\le 15000 b^2 .
\]
The last uses \(\operatorname{tr}A^4=G+q\theta^2\) and \(EG\le8b^2\).

## 2. Filling the missing eigenvalue

Set \(\eta=100\sqrt b,\ \alpha=\operatorname{tr}[A^2\min(A,\eta s)]/q,\ A_*=A+\alpha\nu\nu^\top,\ C=E A_*,\ V=E|A_*-C|^2,\ v=E\alpha\).
Then
\[
 v\le100b,\quad\|C\|_{\rm op}\le 15\sqrt b,\qquad
 V,\ \operatorname{Var}\alpha\ \le 10^7\Delta .                    \tag{x.4}
\]
For the first inequality use \(0\le\alpha\le\theta\le s\), the bulk bound and its exceptional estimate. For the second, \(\|E[A;\mathcal B]\|_{\rm op}\le (15000 b^2)^{1/4}\) by Jensen, and \(E[s;\mathcal B^c]\le5000\Delta\).

To prove the variance bounds use a product cutoff \(\chi\), one on \(\mathcal B\), supported on \(s\le3,\ u\ge.2\sqrt d\), linear in each transition variable. On the support \(H-\kappa_{\max}\ge .19\sqrt d\), hence \(|\nabla A|^2\le 400 K\) by the symmetric slot bound and \(q-\kappa_{\max}^2\ge .19^2\). Also \(|\nabla\chi|\le11|\nabla A|\) and \(|\nabla\alpha|\le4\eta|\nabla A|\) by the eigenvalue Lipschitz calculation of S98w. On this support \(\eta s\ge q/H\). Thus, taking the mean of \((\kappa_i-\eta s)_+\) with weights \(\kappa_i^2/q\),
\[
 \theta-\alpha\le\sqrt{G/q}+(\theta-\eta s)_+
                    \le\sqrt{G/q}+\sqrt G/.19 .
\]
The squared ambient derivative of \(A_*\) is exactly
\[
 |\nabla A|^2+|\nabla\alpha|^2+2|A^2-\alpha A|^2
 \le2|\nabla A|^2+1010G .
\]
Consequently \(E|\nabla^{\rm amb}(\chi A_*)|^2\le 1.1\cdot10^6\Delta\), using \(|A_*|\le3.01\) there. The same estimate applies to \(\chi\alpha\). Apply ordinary even stability to the centered entries and add the exceptional \(L^2\) costs \(\le 10^4\Delta\) to obtain (x.4).

With \(m_C=|C|,\ H_C=\operatorname{tr}C=U-b+v,\ Q_0=1-b/U\), we have
\[
 m_C^2=Q+v^2+\operatorname{Var}\alpha-V,\qquad
 |m_C^2-1|\le 10^8 b^2.
\]
Define
\[
 D_C=\operatorname{tr} C^3-m_C^4/H_C,\qquad
 \ell=H_C D_C/m_C^4,\qquad \theta_C=\operatorname{tr} C^3/m_C^2 .
\]
Both \(D_C,\ell\) are nonnegative by Cauchy. We claim
\[
        \Delta\le b D_C+2\cdot10^8 b\Delta .                       \tag{x.5}
\]
Indeed
\[
 \zeta+v^3\le E\operatorname{tr} A_*^3
 \le \operatorname{tr} C^3+10^8\Delta
\]
by (x.4) and the residual \(\operatorname{tr}[(A_*-C)^2(A_*+2C)]\) after taking expectation: on \(s\le2\) it is bounded by \(3|A_*-C|^2\), and on \(s>2\) by \(10s^3\). Furthermore
\[
 m_C^4/H_C\le (Q_0+v^2)^2/(UQ_0+v)+10^7\Delta
        \le Q_0/U+v^3+10^7\Delta.
\]
The last step is weighted Cauchy. Since \(Q_0-m^2\le110\Delta\), this proves (x.5). No error independent of \(\Delta\) is used.

## 3. Relative angular variance and macroscopic pinning

Let \(B_*=A_*\min(A_*,\eta s)\), keeping the **original** norm s in the cutoff. Its added eigenvalue is \(\alpha^2\), so
\[
 E|B_*-\alpha A_*|^2
       = E[s^4\operatorname{Var}_{\mu}\min(r_i,\eta)]
       \le(.5+170\eta^2)\Delta
\]
by S98w, \(r_i=\kappa_i/s,\ \mu_i=r_i^2\). Moreover \(|E B_*-C^2|\le 5V\). Indeed \(|EA_*^2-C^2|\le V\); if \(s\ge m_C/2\), clipped eigenvalues exceed \(2\|C\|_{\rm op}\), so the trace of \(A_*^2-B_*\) costs at most \(4|A_*-C|^2\) by eigenvalue distance. If \(s<m_C/2\), use \(|A_*|^2\le(1+\eta^2)s^2\le 4|A_*-C|^2\). By Cauchy, \(|E\alpha(A_*-C)|\le10^7\Delta\). Projecting off C after expectation gives
\[
 \begin{split}
 |C^2-\theta_C C| &\le \sqrt{(.5+1.7\cdot10^6 b)\Delta}
                              + 10^8\Delta,\\
 |C^2-\theta_C C|^2 &\le (.5+2\cdot10^9 b)bD_C .
 \end{split}
\]
Here \(\sqrt\Delta\le3b\), and (x.5) was used.

On the other hand the centered \(x_i\nu_j\) tests of R27 give, in the generalized matrix order of S80 when applicable, or simply along eigenvectors of T, a lower bound on C. For clarity one must not infer a noncommuting matrix order from eigenvector diagonal entries. The trace tests for an arbitrary column direction give
\[
 (3-Q) T^2\succeq b(T+NT+TN),\quad T=E x\nu^\top,\quad N=E\nu\nu^\top .
\]
The inverse Lyapunov operator \(F\mapsto\int_0^\infty e^{-tT}Fe^{-tT}dt\) is positive since \(T=EA+bN\succ0\). It gives \((3-Q)T\succeq b(I+2N)\). Therefore
\[
 C\succeq T-bN\succeq b(.5-10b^2) I
\]
since \(N\preceq I\) and \(1-Q\le10b^2\). Consequently
\[
 |C^2-\theta_C C|^2\ge b(.5-10b^2)\operatorname{tr} C(C-\theta_C I)^2
        = b(.5-10b^2)(1+\ell)D_C .
\]
Comparison proves \(\ell\le5\cdot10^9 b\), also when \(D_C=0\).

Finally \(D_C=\operatorname{tr}C(C-m_C^2 I/H_C)^2\le3 b\ell\), since \(H_C\ge .48\sqrt d\). The same spectral floor gives
\[
 (d+1)m_C^2/H_C^2-1\le D_C/(.49 b m_C^2)\le7\ell .
\]
Hence \(U=H_C+b-v\ge (1-2\cdot10^{10} b)\sqrt d\). Together with \(W=(2R-b)(R-U)\) and \(R\le(1+2b^2)\sqrt d\), this proves the first estimate of (x.2). The second follows from \(\zeta=m^2/U+\Delta/b\) and (x.5).

## 4. Separate pressure matching at a knot

Let \(k\ge10^{78}\). At a B058 positive maximizing knot \(m_{\rm vol}=\tau_{k,k+1}=1/2+\sigma\) in **any** prescribed ambient \(N\ge k+1\), suppose the larger minimizing chamber is convex with a smooth compact essential factor of dimension \(n=d+1\). The same argument covers a zero maximizing knot once the value is sharp. The case \(n\le k\) is already excluded by T132 for positive gap (and at zero gap the same comparison forces the winning k-ball if \(n\le k\)). Thus take \(d\ge k\). Put \(\lambda=k^{-1/2}\le10^{-39}\). The first part of S98s (not its uppermost-only second part) gives
\[
 \lambda<b_{k+1}\le b_k\le \lambda+.413\lambda^3,\qquad
 \sqrt\pi\,\sigma\le\lambda/3+\lambda^3 .
\]
The last inequality uses \(B(\lambda)=\int_0^\lambda A(w)\beta(w)dw\) from that proof with \(A\le1,\ \beta\le1/3+.0695 w^2\), and the crossing before \(B(\lambda)+.2\lambda^3\).

The pressure b is a supergradient up to sign. By B053 and concavity the perimeter is \(P\ge1/\sqrt\pi-b\sigma\). Also \(P\le J=j_k(m_{\rm vol})\le1/\sqrt\pi\) by the candidate baseline in S98s. Thus \(0\le g=(J-P)/(1-8\sigma)\le b\sigma/(1-8\sigma)\). The knot pressure bracket now implies
\[
 (1-8\sigma)\lambda\le b\le\lambda+.413\lambda^3 .
\]
In particular \(0.99\le b\sqrt d\le 2\), using R27 for the upper bound. T129 §4 supplies the other inputs of (x.1) on this actual minimizing core (not on arbitrary stable surfaces).

To match pressure and effective dimension use the exact exterior tube. Its ratio satisfies
\[
 \sqrt\pi(1/2-\sigma)\le (1/2-\sigma)/P
 \le \sqrt\pi/2-b/2+\zeta/6+10^8 b^2.                            \tag{x.6}
\]
Here are details to control the sign of the cubic term. On \(\mathcal B\), the exterior integrand at \(t\ge0\) is \(e^{-t^2}e^z\), where
\[
 z=t^2/2-bt+\sum_i(\log(1+t\kappa_i)-t\kappa_i)
 \le t^2/2,\qquad
 -bt+(1-q)t^2/2\le z\le-bt+(1-q)t^2/2+t^3\operatorname{tr}A^3/3 .
\]
Use \(e^z\le1+z+z^2 e^{t^2/2}/2\). On this set,
\(E[(q-1)^2;\mathcal B]\le 60 b^2\) by (x.1) and \(E[(\operatorname{tr}A^3)^2;\mathcal B]\le 60000 b^2\) by §1. Thus the quadratic remainder costs less than \(10^6 b^2\) after integration against \(e^{-t^2}\) (use \(\int_0^\infty t^6 e^{-t^2/2}dt<19\)). Outside \(\mathcal B\) the original integrand is bounded by \(e^{-t^2/2}\); adding back the omitted constant, linear and \(1-q\) terms and using the full nonnegative cubic costs at most \(10^6 b^2\) by §1. Integrate the linearized terms, with \(1-Q\le10 b^2\), to obtain (x.6).

Since \(\sqrt\pi\,\sigma\le b/3+2 b^2\), (x.6) gives \(\zeta\ge b-10^9 b^2\). By (x.2),
\[
 b\sqrt d\le 1+5\cdot10^{11}b,\qquad
 b\sqrt d\ge1-8\sigma .
\]
In particular \(|bR-1|<10^{-7}\). The shell bound (x.2) gives \(W/R^2<10^{-28}\); also \(a=1/R<10^{-14}\). Thus S98v forces a centered ball. A positive gap is impossible and at a zero gap the only available rank in \(n\ge k+1\) is \(k+1\).

**Scope.** This is an ordinary convex exclusion at arbitrary effective rank for those late maximizing knots. The angular argument and the separate pressure argument do not assert convexity for an adverse orientation. They do not use the small-pressure branch of G133 or a finite rank enumeration. The underlying half-value B053 has its own dependencies.
