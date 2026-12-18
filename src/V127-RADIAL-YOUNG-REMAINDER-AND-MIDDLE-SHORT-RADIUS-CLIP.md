# V127. Capitalizing on the radial Young remainder at high curvature

Assume V119, B110, V120 and T151, with the same global fields. This gives a direct variant of B114's upper-tail clip, together with the small-radius charge for \(.152<x\le.38\). Only the **scalar** term in Young's inequality will be improved, leaving every principal gradient weight unchanged. Write \(L=2.875,\ d_m(t)=1-b\min(t,m)\).

### 1. A uniform bound on the regression

For any unit column e,
\[
 |R_h e|
 =|E[qh\nu_{\rm nor}(\nu_{\rm nor}^\top D^{-1}e)]|
 \le (.89\sqrt{.159}+.090)\sqrt{.55/(.9175\cdot.460 b)}<.51/\sqrt b.
\]
Indeed the first factor bounds \(\|sh(\nu_{\rm nor}\cdot w)\|_2\) for every unit w by V119 and B110; the second follows from \(Z\preceq.55 M\), \(D=M-bZ\succeq.9175 M\) and \(D\succeq.460 b I\).

### 2. A sharper base without changing the clipping tail

On \(s\ge2\), use a **local scalar denominator** \(d_m\). Take \(m=2\) when \(b\ge.129\) and \(2.48 h\ge.51/\sqrt b\); otherwise take \(m=L\). The same variational estimate as V94
\[
 E(1-q)h^2\le E\left[\sum_i(1+b\kappa_i/d_L(\kappa_i))(\partial_i h)^2
 +b h^2\sum_i\kappa_i^3/d_m(\kappa_i)+.077s(s-L)_+\right]
\]
holds (use \(m=L\) at \(s<2\)). This local choice is made **after** every differentiation and integration by parts.

Indeed split the normal component and the tangential components in each column \(R_h e_i\), retaining only the latter's diagonal \(\tau=e_i^\top R_h e_i\) when charging its cost. The normal term is bounded by the usual gradient square with denominator \(d_L\). The only new assertion is, for \(\kappa=\kappa_i\ge2\) in the new regime,
\[
 2h\kappa^2\tau-\kappa d_L(\kappa)\tau^2\ \le\ h^2\kappa^3/(1-2b) .
\]
Put \(d=1-2b,\ N=2.48\). Since
\[
 2-Nd-N^2db/4>.012 \qquad (.129\le b\le.15),
\]
completion of a square gives \(\kappa\ge N[d+\sqrt{db(\kappa-2)}]\). Thus \(|\tau|\le Nh\le h\kappa/[d+\sqrt{db(\kappa-2)}]\). It follows that \((h\kappa-d\tau)^2\ge d[d-d_L(\kappa)]\tau^2\), exactly the desired inequality. The tail replacing \(M-bZ\) by the \(d_L\) metric is unchanged and paid by B110.

The Jensen debit on replacing the scalar sum by \(q sx/d_m(sx)\) is at most \(b^2h^2G/(1-bm)^3\), by the same one-sided Taylor formula as V94. We may further replace \(d_m(sx)\) by \(d_L(sx)\) since this only increases the majorant. On \(s\ge2\) both fields satisfy \(h\le.711\). The three upper bounds on the G coefficient are
\[
 \frac{.15^2\cdot.711^2}{.7^3},\qquad
 \frac{.129^2\cdot.711^2}{(1-.129L)^3},\qquad
 \frac{.51^2\cdot.15}{2.48^2(1-.15L)^3},
\]
according to the new regime or the two failures of its hypotheses. These are all less than .03448.

For \(.86\le s\le2\) simply bound the same coefficient by
\(.0225 h_H^2/(1-.15s)^3\). Indeed \(h_H\ge h_L\) on this range, immediately on the left of 1 and by monotonicity on intervals cut by \(1,1.25,1.70,2\), using \(h_H\) at the right and \(h_L\) at the left. The displayed coefficient decreases, as \(2h_H'(1-.15s)+.45h_H=-.094+.05025s-.00376875s^2<0\), so is below .034769 by taking \(s=.86\).

### 3. Small radii at the middle angles

On \(.152<x\le.38,\ s\le.86\) use the *exact* tangent remainder of \(t/(1-bt)\) at \(sx\), namely \(b(t-sx)^2/[(1-bsx)^2(1-bt)]\), as there is no clipping. With \(p=\max\alpha_i\le.725\), the coefficient on G is bounded by
\[
 C(s)=\frac{.0225\max(h_L,h_H)^2}{(1-.057s)^2(1-.10875s)}.
\]
This decreases: the log derivative on the low field is at most \(-.242-.734s+.22275+.022s\) and on the high field at most \(-.44+.245\), by direct differentiation. As \(C(.40)<.03433,\ C(0)=.036864\), the excess over \(.03477G\) is confined to \(s<.40\) and there is below
\[
 .002094\cdot.4^4\cdot.725^2/4<.0000071
\]
using \(\operatorname{Var}_{\alpha_i^2}(\alpha_i)\le p^2/4\).

This absolute debit is absorbed without new scalar tests. On \(.152<x\le.20\), the short reserve in G169 §2 is at least \(.0014-.00070\), unused in the displayed signs. On \(.20<x\le.38\), G167–168 give a cleared coefficient minimum above .0082 up to .70. The clearing multiplier there is at most 1.38, since the radial n is cancelled and the denominator variable d equals 1. Thus the same stated signs still hold with this excess paid. No assertion about \(x\le.152\) or \(x>.38\) at \(s<.86\) is needed in this note.