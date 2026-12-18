# G175. Gauss-resolved small-defect price via two paired Cauchy tests

Use B122's contact hypotheses (.15≤b≤.20), definitions, and its pointwise price \(G/w_0\le\mathscr P_0\), with \(w_0=2q+7(1+s)(s-1)^2+22G\). This lemma is **conditional on this price**; it does not prove full supply or any new pressure strip. Set \(l=L_0/T\) when \(T>0\). Then
\[
 0\le l\le .9,\quad T\ge lU,\quad U=.20+.15l+.12l^2
 \quad\Longrightarrow\quad .49^2\Lambda\le E\mathscr P_0.
\]
Thus the T thresholds at \(l=.45,.55\) are .13131 and .17534. The case \(L_0=0\) is automatic.

## 1. The same Gauss pairing with and without weights

Write
\[
 z=\sqrt{1-k/T},\qquad \rho=EG/(b^2T),\qquad u=E(\Gamma:Y)/(bT).
\]
Here \(z,u,U\) are local symbols, not support variables. In particular \(Y\) and \(\Gamma\) still have the B122 definitions. R161 (161.1) and B122 give
\[
 \begin{split}
 1-.04l&\le u+.20\sqrt{lJ},\\
 j/T&\le J=2.074+.258l+.264\sqrt l\, z-.913z^2-2.575\rho .
 \end{split}
\]
Indeed \(j\le.477 k+2.575(.62k-EG/b^2)+.258H_*+1.16(T-k)\) and \(H_*\le L_0+\sqrt{L_0(T-k)/.96}\).

Write \(m=Es>.963,\ y_0=a/b\le1\). The precise cubic at one is
\[
 h=\frac{E(s-1)^2(s+1)}{b^2}
   =-J_{\rm Jac}(s,1)/b^2+L_0+y_0(1-m)
   \le .037+T(l+\sqrt{l/.96}\, z),
\]
by expansion \(J_{\rm Jac}(s,1)=E[(1-q)s]-Bm\) and R161 §1's Jacobi Cauchy. Equivalently \(h-H_*=y_0(1-m+\Lambda/(1+\sqrt{1-B}))\); the .037 is **not** a bound on this difference. B122 §2 now implies
\[
 E w_0|Y|^2\le 2(.3568)+7(1.33)(.04)h+22(1.33)(.04)T\rho
 \le .728+T(.373l+.381\sqrt l\,z+1.171\rho).
\]
Suppose the claimed price fails. With \(C=.49^2=.2401\), weighted Cauchy yields
\[
 u^2\le C l \left[\frac{.728}{lU}+.373l+.381\sqrt l\, z+1.171\rho\right].
\]
There is a second bound: since \(\Gamma:\alpha=0\), we can replace \(Y\) in the pairing by \(A-a\Pi\). Ordinary Cauchy and \(V_A=E|A-a\Pi|^2=da^2-1+B-\Lambda\le.37\) by R161 give \(u^2\le .37\rho/(lU)\).

## 2. Balancing the two tests

Take \(\beta=.08+.4l-.3l^2\) and put
\[
 D=.37-1.171Cl^2U,\qquad N=.37\beta-.103l^2U .
\]
Both are positive (degree-four Bernstein minima on \([0,.9]\) exceed .2715 and .0295). Also \(N\le \beta D\) since \(0<\beta<.214\). By Young
\[
 (1-.04l)^2\le (1+\beta)\left[u^2+\frac{.04l}{\beta}J\right].
\]
Use the first bound on \(u^2\) with coefficient \(N/(\beta D)\), the second with the remaining coefficient. The coefficient of \(\rho\) cancels exactly. Maximize the resulting concave quadratic in z on the entire real line. Multiplying by \(\beta D^2U\), the following polynomial must be nonpositive:
\[
 (1-.04l)^2\beta D^2U-(1+\beta)\left[
  NDC(.728+.373l^2U)+.04l(2.074+.258l)D^2U+
  \frac{l^2(.381CN+.264(.04)D)^2 U}{4(.913)(.04)}\right].
\]
Its degree-14 Bernstein minima on \([0,.3],[.3,.6],[.6,.8],[.8,.9]\) exceed respectively
\(3\cdot10^{-6},1.99\cdot10^{-5},2.83\cdot10^{-5},2.91\cdot10^{-5}\) (exact companion). This contradiction proves the stated price.

**Independent review.** The coordinator rederived the cubic centering, the trace replacement and exact cancellation of the Gauss defect. The polynomial signs are the author's exact replay.