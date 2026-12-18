# R167. Bearing the clipping error by a positive contraction

**Scope.** Assume \(Z=EA^2=E q\nu\nu^\top\preceq c M,\ M=EA,\ M-bZ=:D\succeq gbI,\ Z\preceq zI\) at a T133 contact and \(0<b\le p,\ pc<1,\ 2p\sqrt z<1\). Let
\[
 R_h=H D^{-1},\qquad H=E qh\nu\nu^\top,\quad q=|A|^2=s^2.
\]
In V94, the clipping error need only be
\[
 b^2\|R_h\|_{\rm op}^2\,E\sum_i\kappa_i(\kappa_i-L)_+ .
\]
Indeed the discarded term when \(D\) is changed to \(E[A(I-b\min(A,L))]\) inside the variational identity is exactly \(b^2 E\sum_i\kappa_i(\kappa_i-L)_+ |R_h e_i|^2\) in principal directions. The Frobenius norm remains admissible but is unnecessary. This refinement also keeps the support-sensitive threshold in R212.

Here are uniform upper bounds on \(b^2\|R_h\|_{\rm op}^2\). Column I holds whenever \(0\le h\le1.28\); column II holds for **any** blend \(h\) of the two T158 fields, or any nonnegative field not exceeding their maximum. Only that hypothesis on the trial h is used; no higher-band derivative or scalar comparison is asserted. Write \(h_{\rm rad}=E(s-1)^2(s+1)/b^2\).
\[
\begin{array}{c|rrr|r|rr}
 b & c&g&z&h_{\rm rad}< &{\rm I}&{\rm II}\\\hline
 [.15,.20]&.73&.437&.238&.616&.087&.061\\
 [.20,.22]&.85&.414&.268&.782&.157&.111\\
 [.22,.25]&1.10&.346&.355&1.114&.474&.336
\end{array}
\]
The inputs are V130, R165 and R166 respectively. For the column I estimates no input on \(h_{\rm rad}\) is required.

## 1. A two-dimensional compression

Jensen gives \(M^2\preceq Z\), hence
\[
 m I\preceq D\preceq M-b M^2\preceq U I,\qquad m=gb,\quad U=\sqrt z-bz .
\]
For \(0\le h\le h_0\) we have \(0\preceq H\preceq h_0 Z\preceq h_0 c D/(1-bc)\). Thus \(R_h\) is \(h_0 c/(1-bc)\) times a similarity \(D^{1/2}P D^{-1/2}\) of a positive contraction P. By spectral decomposition the contraction is a convex combination of orthogonal projections. For such a projection and arbitrary w put \(u=P w,\ v=(I-P)w\). For nonzero u,v the compression of D to their span in these two orthonormalized directions has eigenvalues \(m\le l\le h'\le U\). Its squared off-diagonal entry divided by the product of the diagonal entries is at most
\[
 1-\frac{4lh'}{(l+h')^2}\le\left(\frac{U-m}{U+m}\right)^2
\]
by the determinant and trace. Hence completing the square in \(|D^{1/2}v|\) gives
\[
 |D^{1/2}(u+v)|^2\ \ge\ \frac{4mU}{(U+m)^2}|D^{1/2}u|^2 .
\]
This also holds for a zero component. It yields the required operator bound without assuming that H and D commute.

In particular
\[
 b\|R_h\|_{\rm op}\le h_0\,A(b),\qquad
 A(b)=\frac{bc}{1-bc}\frac{U+m}{2\sqrt{mU}}\le A(p).
\]
Indeed \(b^2(U+m)^2/(4mU)=b(U+m)^2/(4gU)\) is increasing since \(g\ge z\) on the first two rows; even without this, \(bU\) increases from \(2p\sqrt z<1\), and \((1+m/U)^2\) increases as well. For the three rows, \(A(p)\) is less than \(.229936,.309345,.537520\), respectively. This proves column I.

## 2. Truncate the multiplier, not the curvature

The T158 trials obey
\[
   q(h-1.05)_+\le .075(s-1)^2(1+s).
\]
For \(s\ge1\) both fields are already \(\le1.05\). On \([0,1]\) subtract \(s^2(h-1.05)\) from the right side. For the low and high fields respectively the results are
\[
 .075-.075s-.305s^2+\alpha s^3+\beta s^4,\qquad
 (\alpha,\beta)=(.230,.235),\ (.395,-.032).
\]
Both decrease through .5 (the derivatives are convex and negative at both endpoints of this subinterval), and are convex thereafter. Their tangent lines at .592 and .658 respectively have positive slopes and exceed .00009 at .5. This proves the test.

Apply §1 only to \(\min(h,1.05)\). The excess makes a positive matrix with trace at most \(.075 b^2 h_{\rm rad}\), so
\[
 b\|R_h\|_{\rm op}\le1.05 A(p)+.075 p^2 h_{\rm rad}/g.
\]
Squaring gives respectively less than \(.060350,.110005,.335807\), proving column II. More generally if \(s^2(h-h_0)_+\le\eta(1+s)(s-1)^2\), replace \(1.05,.075\) by \(h_0,\eta\).