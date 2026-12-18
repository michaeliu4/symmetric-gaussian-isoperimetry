# B114. Global angular clipping interface at b≤.15

Use V119, V120, T150–151 and the common R200a high trial. Let \(L=2.875\),
\(d_m(t)=1-b\min(m,t)\), \(\mu=sx\), \(c_0=.03477\), and keep B110's .077 tail allowance. There is a choice of the pointwise Young metric (below) for which the scalar inequality may retain the original fixed-\(L\) mean term and tail and charge only \(c_0G\) for the angular Jensen debit when \(s\ge.86\). At \(s<.86\) the surplus above \(c_0G\) is at most .00012 **in the unscaled scalar inequality**. At \(x\le.152\) the surplus can be handled without that absolute debit by the B102 argument below. This note isolates the clipping interface, not the remaining mixed scalar or gradient proof.

### 1. Exact local angular remainder

For \(\rho(t)=t/d_L(t)\) and \(\mu\le L\), the B102 tangent identity gives
\[
 b h^2 q\left[\sum_i\alpha_i^2\rho(\kappa_i)-\rho(\mu)\right]
 \le \frac{b^2h^2}{d_L(\mu)^2 d_L(s p_{\max})}G ,
 \qquad p_{\max}=\max_i\alpha_i .
\]
If \(\mu\ge L\), the left side is nonpositive by the linear upper bound \(\rho(t)\le t/d_L(L)\). This is the base-term convention: the radial contribution is \(h^2[(q-1)+bq\mu/d_L(\mu)]\), not a one-sided secant of the entire scalar expression.

For \(s\le2.5\) the denominator is bounded below by \((1-.15s)^3\). For \(s<1\) the two candidate h fields are precisely the V120 and R200a polynomials; for \(1\le s\le2.5\) the high field is polynomial and the low field is \(.89s^{-3/4}\). The exact companion proves the coefficient is below .0381 on \([0,.70]\), .0352 on \([.70,.86]\), and .03477 on \([.86,2.5]\). In the last interval the low field above one is elementary separately: the log derivative of \(s^{-3/2}(1-.15s)^{-3}\) changes from negative to positive, so its maximum is at an endpoint, each below the target after multiplying by \(.0225(.89)^2\). Since \(V\le4/27\), the maximum extra cost on the first two sectors is bounded by \(.00333(4/27)(.70)^4\) and \(.00043(4/27)(.86)^4\), respectively; both are \(<.00012\).

### 2. High radii: a change of metric paid by the old mean term

B110 and \(Z\preceq .55 M,\ D=M-bZ\succeq .9175 M,\ D\succeq .460b I\) give
\[
 \|R_h\|_{\rm op}^2\le K_*/b,\qquad
 K_*=\frac{.55}{.9175\cdot.460}(.89\sqrt{.159}+.090)^2<.258 .
\]
Indeed, by Schur on the q-weighted normal covariance,
\(\|Z_hD^{-1/2}\|_{\rm op}^2\le .55\|E[q h^2\nu\nu^\top]\|_{\rm op}/.9175\), and the latter square root of the norm is at most \(.89\sqrt{.159}+\sqrt{Eq(h-.89)^2}\). B110's mean-centered estimate makes the last root less than .090. The exact tail error of the metric \(A d_L(A)\) is \(b^2\sum_i\kappa_i(\kappa_i-L)_+|R_he_i|^2\) at a point (and is already paid in B110). The metric may be chosen pointwise **after** the normal integration by parts; its derivative is never taken. In the gradient cost either metric below is dominated by the one with clipping at 4 used in T151.

When \(s\ge2.5\) we have \(h\le.59953125\) from the two trials. If the original coefficient is at most \(c_0\), keep L. Otherwise \(\mu>2.4,\ b>.14\): indeed at \(\mu\le2.4\) the coefficient is at most \(.15^2(.59953125)^2/(.64^2\cdot .56875)<.03477\), and at \(b\le.14\) it is at most \(.14^2(.59953125)^2/(1-.14L)^3<.03477\). We already covered \(\mu\ge L\), so assume \(2.4<\mu<L\). Switch at this point to the positive metric \(A d_2(A)\). Its angular Jensen term is nonpositive because \(\mu>2\).

The added metric tail is bounded by
\[
 b^2 q\|R_h\|_{\rm op}^2\frac{L-2}{L}
 \le bq K_*\frac{L-2}{L}.
\]
This is the exact eigenvalue bound
\(t[(t-2)_+-(t-L)_+]\le (L-2)t^2/L\). The saving in the mean term from using \(d_2(\mu)\) is
\[
 b^2 q\,\frac{h^2\mu(\mu-2)}{(1-b\mu)(1-2b)} .
\]
Since a switch was needed, \(h^2>c_0(1-bL)^3/b^2\). After dividing the two costs by \(bq\), the saving is therefore at least
\[
 c_0(.96)\frac{(1-bL)^3}{b(1-2.4b)(1-2b)}
 \ \ge\ .0913841\ >\ K_*(L-2)/L .
\]
The quotient decreases to \(b=.15\): its logarithmic derivative is
\(-3L/(1-bL)-1/b+2.4/(1-2.4b)+2/(1-2b)<0\). The last budget is \(<.078500\). Thus keeping the claimed fixed-L base and original tail, after the local switch, is legitimate. No clipping cost was paid twice and no gradient quotient changed.

### 3. Small-radius use and the common derivative budget

At \(x\le.152,s\le.5\), B102 supplies a separate \(.038G\) above the required W. Spend at most \((.036864-.03477)G\) for the angular surplus and at most .011G for the entire T151 hinge there: \(J_F/V\le2.4(.492-.32)^3/[.492(.492-.152)]<.074\), and the exact value of that rational quotient times .15 is \(<.011\). For this bound \(g(x)=0\), and \(g(t)/[t(t-x)]\) is increasing on the only active branch \(.32\le t\le p_{\max}<.492\); \(\nu=s\). Hence do **not** also spend the same low-s B102 reserve in T152 when using this payment.

For the other short-radius angles the universal .00012 loss is to be paid by the unscaled scalar reserve on their stated cells. V127 provides a sharper direct check for \(.152<x\le.38\). Once every such scalar cell is accounted for, one may use the single global V93 bound \(EG\le .62EK\) with
\[
 .006+.62(.012+.03477)=.0349974<.035 .
\]
This leaves T151's common .035K budget sufficient without applying V93 on a subregion or assuming any pointwise curvature cap.
