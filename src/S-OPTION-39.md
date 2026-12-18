# S-OPTION-39. Keep the old regression under a radial weight

**A structural estimate for G318, not a new exclusion.** Use its radial notation with *unscaled* positions \(y\), original Gaussian drift energy, \(p=a\,y\cdot\nu,\ L=a^2(|y|^2-E|y|^2),\ r=1+bL/(4a)>0\). Let \(P\) be any odd scalar or vector with \(EPy^\top=0\), and set \(Q=rP\). In particular \(P=aKy-\nu/p\) uses the original matrix K of R333, without any change in the centered or inverse column estimates.

At either of the R333 knots and ranks of S99z one has
\[
 E|\nabla_y Q|^2\ge 1.640\,E|Q|^2.
\]
This uses R333, R337 and S99o0 only (the elementary radial variance below is also V247 §1). If instead the spectral lower bound of T268c is used, the conclusion strengthens to \(1.666\). Neither bound is asserted for arbitrary unweighted centering constraints on a different core.

### 1. Fit the shifted regression rather than the positions

Let the post-position odd spectral bound be \(1+\sigma\), \(\sigma=.684\) or \(.710\). With \(\Sigma=Eyy^\top,\ F=E\nu y^\top,\ A_\sigma=\sigma\Sigma+bF\), set
\[
 C=\sigma+ab,\qquad \xi=b\nu+\sigma y-Cy/r.
\]
By T213.1, since \(E[Qy^\top/r]=0\), it suffices to prove \(E\xi\xi^\top\preceq.044 A_\sigma\). Indeed this gives \(|A_\sigma^{-1/2}E[\xi Q^\top]|^2\le.044 E|Q|^2\) by Cauchy on each column. There is no factor depending on the dimension.

For unit e put \(t=e\cdot y,\ n=e\cdot\nu,\ h=1-r^{-1}\). The integrated divergence of \(h^2 t\Pi e\), with \(\operatorname{div}_\gamma\Pi e=bn-t\) and \(\nabla_y h=ab\,\Pi y/(2r^2)\), gives
\[
 E h^2t^2=E[h^2(1-n^2)+b h^2tn+ab h t(t-pn/a)/r^2].
\]
Use this equality with coefficient \(2C\), not \(C^2\), in the square of \(b(n-at)+Cht\). Since \(1+h-p/r^2=(3-h)h-(p-1)/r^2\), it gives exactly
\[
\begin{split}
 E(e\cdot\xi)^2={}&b^2 E(n-at)^2+2C E h^2\\
 &+C E\left[-(2-C+2ab(2-h))h^2t^2-2h^2n^2
       +2b(3-h)h^2tn-2b(p-1)htn/r^2\right].
\end{split}
\]
This cancellation is why the residual works without a new fit. Completing first the square in \(hn\) in the middle two terms and then the square in \(ht\) shows the last line is at most
\[
 C E\frac{b^2(p-1)^2n^2}{r^4 d(h)},\qquad
 d(h)=2-C+2ab(2-h)-b^2(3-h)^2/2.
\]

### 2. Scalar endpoints

Write \(D_*=E|ay|^2-1\). By R333 and R337, \(D_*<.228,\ B=b/a<1.191,\ p>.347\), so \(r>1-1.191(1.228-.347^2)/4>.670\), \(-.5<h<1\).
Also \(v=E(p-1)^2<.00535\) and \(EL^2\le2.030\,a^2D_*\). For the latter, \(\mathscr L_y L=2(L-ab(p-1))\) gives
\(EL^2=2a^2(D_*-v)+ab E L(p-1)\); complete the square in \(\sqrt v\).
Thus
\[
 E h^2\le b^2(2.030)(.228)/(16\cdot.670^2).
\]
Use \((a_-,a_+,b_-,b_+,w,v_*)\) equal to
\((.2864,.3329,.3349,.341,.73,.360)\) or
\((.2755,.3159,.3176,.3229,.67,.325)\)
by R333. Put \(C_+=\sigma+a_+ b_+\). By concavity in h,
\[
 d(h)\ge d_-=2-C_++5a_-b_--3.5^2 b_+^2/2
\]
(the endpoint \(h=1\) is higher). Consequently the two error terms together cost at most
\[
 M=C_+ b_+^2\left[\frac{2.030(.228)}{8\cdot.670^2}
                         +\frac{.00535}{.670^4 d_-}\right].
\]

Let \(v_e=En^2\le v_*,\ f=Etn\ge v_e/w,\ Et^2=1-v_e+bf\). The remaining comparison
\[
 b^2[v_e-2af+a^2(1-v_e+bf)]+M
 \le .044[\sigma(1-v_e+bf)+bf]
\]
is worst at \(f=v_e/w\), then affine in \(v_e\). At zero, \(a_+^2b_+^2+M<.044\sigma\). At \(v_*\), the bracket on the left decreases in a, so use \(a_-,b_+\) there, \(b_-\) on the right. For reproduction, in order \((\sigma,k)\) the resulting strict comparisons are:
\[
\begin{array}{rr|rr|rr}
 \sigma&k&d_->& M<&\mathrm{left}<&\mathrm{right}>\\\hline
 .684&9&.9698&.014491&.031214&.031498\\
 .684&10&1.0128&.012711&.025311&.031730\\
 .710&9&.9438&.015036&.031759&.032419\\
 .710&10&.9868&.013190&.025790&.032678
\end{array}
\]
Use the unrounded expressions in these comparisons. This proves the shifted Gram bound and hence both assertions. In G318's convention the gradient is multiplied by \(1/a\), so the corresponding two constants are divided by \(a^2\).

S38a's conditional skew cancellations already occur in S98zzzv §1 via a radial ODE; the enclosed-volume proof, flexible skew multipliers and perpendicular debit are complementary. None is needed here.