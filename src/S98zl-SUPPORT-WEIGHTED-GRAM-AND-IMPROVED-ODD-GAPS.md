# S98zl. A support-weighted matrix comparison and odd gaps through .17

**Scope.** All hypotheses and notation of S98zh, S98zj, S98zk: an actual dimension-free T133 maximizing positive contact, bottom effective rank \(n=k+1\), with \(b\le .17\). Again these are necessary inequalities, not exclusion, and use the free-line tests. Denote the two odd spectra of \(-\mathscr D\) and \(-\mathscr D-q\) respectively by \(\lambda_j,\mu_j\), with increasing multiplicity. Then
\[
\begin{array}{c|c|c|c}
 b\le\alpha & l=\Lambda/(a^4 S)< & \lambda_{n+1}> & \mu_{n+1}>\\\hline
 .12&.57&1.29&.23\\
 .15&.62&1.24&.17\\
 .17&.67&1.19&.10
\end{array}                                                         \tag{zl.1}
\]
Thus the odd kernel of the shifted Jacobi form is exactly the n translation modes throughout this range. No new pointwise or assumed relative-shell input is used.

## 1. A direct route from the inverse price to the cubic price

Write \(M=EA,\ Z=EA^2,\ C=E(A+a\nu\nu^\top),\ N=E\nu\nu^\top,\ J=Z-aM,\ e=A-a\Pi\) and \(p=au=1+a^2 F\). A support-weighted Schur complement gives
\[
 \operatorname{tr}J(E[A/p])^{-1}J
    \le E p\operatorname{tr}(Ae^2)=a^3 S z, \qquad
 z=E u\operatorname{tr}(Ae^2)/(a^2 S).
\]
Indeed the two matrices in the Gram inequality are \(A^{1/2}/\sqrt p,\ \sqrt p A^{1/2}e\). The point is to match the precise weight in the odd upper estimate on z, not to lose a factor \(1/\inf p\).

Set
\[
 m=.497-3.24a^2,\qquad c=1.79+.79(3.24a^2)/m.
\]
Then \(M\succeq ma I\) by (zh.2) and S98zj's \(N\preceq3.24a^2 I\), and \(Z\preceq caM\). For the latter, use
\[
 Z+a^2N=C^2+D_e,\qquad
 D_e=E(e-Ee)^2,\quad |C/a-I|^2+\operatorname{tr}(D_e)/a^2\le S<.62
\]
with Frobenius norm. For any eigenvalue t of \(C/a\) one has
\[
 t+\operatorname{tr}(D_e)/(a^2 t)
 \le 2-(1-S)/t\le1+\sqrt S<1.79.
\]
Thus \(Z+a^2N\preceq1.79a C\), proving the bound by writing \(C=M+aN\).

Using \(A\preceq H I\preceq u I\), expand exactly
\[
 E[A/p]=M-a^2 E(FA)+a^4E(F^2 A/p)
 \preceq M+a^3 [\sqrt{v S}(\sqrt S+1.8a)+v S] I\preceq \rho M,
\]
where \(\rho=1+a^2[\sqrt{v S}(\sqrt S+1.8a)+vS]/m\).
Indeed \(EF=0\), whence \(E(FA)=E(Fe)-aE(F\nu\nu^\top)\); bound these two terms by Cauchy, using \(E|e|^2\le a^2 S\), \(EF^2=vS\), and \(E\nu_i^4\le E\nu_i^2\le3.24a^2\) in every unit direction. The last term uses \(A/p\preceq I/a\). This proves
\[
 E[A/p]\preceq\frac{\rho}{1-Bc a^2}(M-bZ).
\]
Combining the Gram estimate with T134 (134.2) now gives the useful feedback
\[
                     l\le\frac{B\rho\,z}{(1-B^2a^4)(1-Bc a^2)}.          \tag{zl.2}
\]

Here is the arithmetic of the resulting bootstrap. Use \(v\le l/2,\ S\le.62,\ B\le B_0\) and S98zh §6
\[
 z\le B/2+a^2\left[2.125^3\sqrt{.62}
                 (\sqrt{l/2+.02}+.077)^3-.285l\right].
\]
The bracket is positive and increasing on \([.14,3.3]\) by differentiation. Replace \(a\) by \(\alpha\) on the right, including in m,c. The bounds \(B_0\) follow from \(B^2\le(1+.413/d)^2(1+B/d)\), \(d\ge\alpha^{-2}\), starting with \(B<1.03\). From the old \(l\le3.3\), successive upper bounds from (zl.2) are
\[
 \begin{array}{c|c|l}
 \alpha&B_0&\text{successive rounded upper bounds}\\\hline
 .12&1.014&.87,\ .59,\ .57\\
 .15&1.022&1.11,\ .69,\ .63,\ .62\\
 .17&1.03&1.33,\ .80,\ .69,\ .67
 \end{array}
\]
All endpoints may be checked by rounding square roots upwards to \(10^{-6}\).

## 2. Feedback into the two spectral counts

For S98zj, write \(l_0\) for the new l bound in each row of (zl.1), \(s=\sqrt{.62\,l_0/2}\); thus \(\|F\|_2\le s\) replacing \(1.012\) there. Keep \(h_0=2,1.8,1.7\) and the same \(1.779\) fourth-moment constant in its §3. For a proposed upper bound \(1+\sigma_*\) on \(\lambda_{n+1}\) one may use \(M_4\ge1.2\cdot3^{1+\sigma_*}\) for the squared \(L^4\) estimate there. The upper bound for \(a/T_f\) now reads
\[
 D_* \ \ge\
 \frac{\tfrac14(1+s\alpha M_4/h_0)
 +\tfrac{\alpha}{h_0}[(1+1.03\alpha^2)(1+\sigma_*)+\alpha^2 M_4(1.117+1.03s\alpha^2+1.779)]
 +.515\alpha^2+.266\alpha^4(1+s\alpha^2 M_4)}
 {1-2.03\alpha^2}.
\]
The following substitutions using (zj.5–6) improve the old lower bounds successively, contradicting the proposed upper bounds. In the last row start from the known shift \(>.075\); for \(J_e(.118)\) the monotonicity of \(a^3/(s_0+1.03a^2)^2\) still holds since \(3s_0>1.03\alpha^2\).
\[
\begin{array}{c|c|c|c|l}
 \alpha &\sigma_*& M_4&D_* &\text{upper bounds}\\\hline
 .12&.29&4.96&.392& J_e(.25)<.419\\
 .15&.24&4.69&.457& J_e(.19)<.522,\ J_e(.23)<.507\\
 .17&.19&4.44&.506& J(.075)<.762,\ J_e(.118)<.691,\ J_e(.15)<.636,\ J_e(.18)<.606
\end{array}
\]

For S98zk, its auxiliary first-eigenvalue estimate \(\lambda_1>.797\) now holds across all rows, since
\(1-\alpha^2(1.65+7.2s)>.85\). Its gradient bound may be replaced by
\[
 \|\nabla p\|_2\le D_*'=\alpha^2\sqrt{.62[l_0+2\alpha^2(.664+3.10l_0)]}.
\]
Indeed \(\|\nabla p\|_2^2\le a^2{\cal Q}_1(x)\le a^4 S (B+l-2z)\) by S98zh §6, and \(z\ge B/2-a^2(.664+3.10l)\) by the final paragraph of S98zk. Nothing in this lower bound uses the spectral estimates. Repeat (zk.2–4); the derivation of (zk.3) holds for every \(\mu<1/2\). With \(D_*'\) in place of D, the following bounds on the left and right sides of (zk.4) follow by substitution with \(M=3/(1-2\mu_*)\) and \(\mu\le\mu_*\):
\[
\begin{array}{c|c|c|c|c|c}
 \alpha&\sigma_*&\mu_*&K&\text{left}>&\text{right}<\\\hline
 .12&.29&.23&10&.2859&.2733\\
 .15&.24&.17&8&.2357&.2348\\
 .17&.19&.10&6&.1850&.1776
\end{array}
\]
This proves (zl.1) and extends the two regression inequalities of S98zk to the new values of \(\mu_*\).
