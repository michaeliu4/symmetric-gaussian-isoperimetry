# Rank R133. A cap-free angular split and the complementary Ky Fan test

Use T124–126, B052 and S98j notation in the conditional finite dimension-free half-winner setting. In particular \(b<.06454,\ X=1-Eq,\ B=b/U,\ X\ge B\ge b^2/2\), \(q=s^2\), \(p=u/U=1+z,\ \zeta=E\operatorname{tr} A^3<7.7325b\). Set
\[
 \theta_i=(4/5)^{i-1},\qquad J=\sqrt{\sum\theta_i\kappa_i^2},
 \qquad y=Y/\sqrt2=\sqrt{q-J^2},\qquad \omega=\sum\theta_i\kappa_i^3
\]
in descending principal order. Thus \(s=|(J,y)|\) with the two coordinates nonnegative. Write \(j=EJ,\ m=Es\).

**Conclusion.** These hypotheses force, in particular,
\[
 EJ^2<.160852+6.186 b-2.658X<.56010-2.658 X,\qquad
 E y^2>.43990+1.658X,\qquad E y>.6536.                              \tag{133.1}
\]
No curvature aperture is assumed. In addition to S98j there is the complementary law, for each real c,
\[
 2 E[J-j-(j+c)z]^2+(j+c)^2 B
 \le b E\omega-2c E(q-1)J+c^2 X.                                   \tag{133.2}
\]
At \(c=b/2\) its RHS becomes
\[
 b E[J(1-y^2)]-b E[J^3-\omega]+(b^2/4) X ,
\]
where \(J^3-\omega\ge J^2(J-\kappa_1)\ge0\). Thus no positive cubic tail remains.

**Proof of (133.1).** A quick estimate comes by Cauchy on \(F=E\sum \kappa_i^3/(1+\kappa_i)<3.093 b-1.329 X\) (T124.4). With \(t=\|J\|_2\),
\(t^4\le F E\sum \theta_i^2\kappa_i(1+\kappa_i)\le F(\sqrt{125/61}\,t+t^2)\).
For the sharper assertion, for \(0\le v\le1,\ r\ge0\),
\[
 v r^2-\frac{2r^3}{1+r}\ \le\ v^3\left(\frac1{27}+\frac{2v}{81}+.029v^2\right).
\]
For v positive the maximum in r occurs at \(v=r(3+2r)/(1+r)^2,\ 0<r\le(\sqrt5-1)/2<.619\). Its value divided by \(v^3\) is \((1+r)^4/(3+2r)^3\). Multiply the difference by \((1+r)^4(3+2r)^3\) and divide by \(r^2\); the required polynomial is
\[
 \frac{11141}{3000}+\frac{19223}{2700}r-
 \frac{478}{225}r^2-\frac{31468}{2025}r^3-\frac{31106}{2025}r^4-\frac{64604}{10125}r^5-r^6.
\]
It is concave and positive at 0 and .619. Sum with \(v=\theta_i,r=\kappa_i\); the three geometric series on the right total at most
\(1/[27(1-.8^3)]+2/[81(1-.8^4)]+.029/(1-.8^5)<.160852\).
This proves the squared bounds. For the mean use (j.1) **at h=s** and the two centered tests \(s-mp\) and \(Y-EY\); then
\[
 2E(s-mp)^2+m^2 B+2 E(1+q)(y-Ey)^2\le b\zeta.                       \tag{133.3}
\]
This is an alternative to the shifted h in (j.4) when the B052 cubic bound is available. Therefore \((Ey)^2>.43990+1.658X-(7.7325/2)b^2\ge .43990-(7.7325/2-.829)(.06454)^2>.6536^2\).

**Proof of (133.2).** The weighted Ky Fan norm J on nonnegative A extends to a convex spectral norm on all symmetric matrices by sorting absolute eigenvalues: \(J^2\) is the maximum over orthogonal frames of \(\sum\theta_i|A e_i|^2\), so J is a supremum of norms. At repeated positive eigenvalues, every spectral subgradient supported by a maximizing frame pairs with \(A,A^2\) as \(J,\omega/J\), respectively. The same pairings hold on the convex hull, including at zero eigenvalues if \(s>0\). The weak chain rule for the intrinsic drift thus gives
\(D J\ge (1-q)J-b\omega/J\). For instance smooth the convex function on symmetric matrices with a rotationally invariant mollifier, use its nonnegative Hessian in a parallel frame and pass to the limit by compactness. Multiply by J, not by \(J+c\), obtaining
\[
 E|\nabla J|^2\le E(q-1)J^2+b E\omega.
\]
Stability of \(J+c-(j+c)p\), using \(Lp=2p-B\), gives
\[
 E|\nabla J|^2\ge E(q-1)(J+c)^2+2E[J-j-(j+c)z]^2+(j+c)^2 B.
\]
Subtract. This proves (133.2) for either sign of c. Optimizing c also yields
\[
 |E(q-1)J-2E(J-j-jz)z+j B|^2
 \le (X-B-2Ez^2)\,[bE\omega-2E(J-j-jz)^2-j^2B].
\]
The inequality includes the degenerate zero-quadratic-coefficient case.

**Angular triangle.** For instance the 1-Lipschitz property of the Euclidean norm, applied around the vector \((j p,Ey)\), implies
\[
 (m-j)\|z\|_2\le
 \|s-mp\|_2+\sqrt{\|J-jp\|_2^2+\operatorname{Var} y},
 \qquad m-j\ \ge\ \frac{(Ey)^2}{m+j}>.24 .
\]
Indeed the covariance with p of \(\sqrt{j^2p^2+(Ey)^2}\) is at most \(jE z^2\). The last bound uses \(m\le1,j<.749\) and Jensen in the plane. These facts supply a noncollapsing angular coordinate and complementary pressure controls, not yet the sharp scalar normal comparison.
