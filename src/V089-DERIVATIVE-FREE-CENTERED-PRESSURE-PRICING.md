# V89. Derivative-free centered pricing at a general mass

This note records exact reductions, **not** a solved comparison. Use the compact smooth ordinarily stable convex setting of V88, and notation there, but now assume only \(M\succeq m_0 I,\ bZ\preceq r M\) with \(m_0>0,\ 0<r<1\); no particular b or mass range. In the T129 dimension-free aperture these hold with \(r=.8,\ m_0=b(1-X)/(2+X)\); for \(b\le .06454\) the sharper T129 §4 gives \(r=3b\) and V88's \(m_0\). The V88.1 argument holds unchanged. In V88.2 replace \(1-3b\) by \(1-r\). The only geometric inputs in the reductions here are ordinary stability, the T125 block comparison under these bounds, and the Simons and tube identities.

## A centered weighted bound

Let \(Z_g=E qg\,\nu\nu^\top,\ \bar g_q=E qg/Q,\ V_q(g)=E q(g-\bar g_q)^2\); \(D=M-b Z,\ Q=Eq,\ B=b/U,\ X=1-Q,\ \Lambda=X-B\). Use the nonnegative quantity
\[
 \mathcal R=b\left\|Z-\frac Q{\operatorname{tr}D}D\right\|_D^2,\qquad
 \Delta=1-B(1+Q)>0.
\]
In particular \(\Lambda\le\Delta\mathcal R\) and
\[
 \mathcal R\le\frac{b}{(1-r)(1-bt)^2}
 E\sum_i\frac{\kappa_i^2(\kappa_i-t)^2}{(1-\eta)m_0+\eta\kappa_i}
 \qquad(0\le\eta\le1,\quad t\ne1/b).
\]
For every smooth even scalar h,
\[
 E(1-q)h^2\le E|\nabla h|^2+ \frac{B (E qh)^2}{\Delta}
  +\left(|\bar h_q|\sqrt{\mathcal R}
         +\sqrt{\frac r{1-r}V_q(h)}\right)^2 .                         \tag{89.1}
\]
There is **no** added gradient price and no curvature cutoff. To prove this, start with T125 before its last Schur step, i.e. with \(b\|Z_h\|_D^2\) as the whole pressure correction. Orthogonally project \(Z_h\) in the D norm onto the D direction; its coordinate is \(E qh/\operatorname{tr}D\), giving exactly the middle term. The residual splits as \(\bar h_q[Z-QD/\operatorname{tr}D]+Z_{h-\bar h_q}\). Finally, for any g, since \(bZ\preceq [r/(1-r)]D\),
\[
 b\|Z_g\|_D^2\le \frac r{1-r}\operatorname{tr}(Z_g Z^{-1} Z_g)
 \le \frac r{1-r} E qg^2 .
\]
Here \(Z\succ0\) by \(Z\succeq M^2\); the last step is Schur for \(\sqrt q\nu\) and \(g\sqrt q\nu\). Apply triangle. At a pressure sphere and h constant this is an equality since \(\mathcal R=0,\ Q=1-B\).

## A scalar reduction without any inverse-radial factor

Let \(h=h(s),f=f(s)\) be Lipschitz, \(s=\sqrt q\), \(P(s)\ge0\) locally absolutely continuous, \(P'\ge h'^2+f'^2\) a.e.; write \(K_0=|\nabla A|^2-|\nabla s|^2,\ p=u/U,\ a=\operatorname{tr}A^3/s^3\). Take the desired pressure intercept C with \(C\ge b/2\) and
\[
 Y(A)=\int_{\mathbb R}(C+(b/2)\operatorname{sgn} t)e^{-bt-t^2/2}
 \prod_i (1+t\kappa_i)_+ e^{-t\kappa_i}\,dt .
\]
The nearest-foot inequality in outward convention \(H=u-b\) is \(P_\gamma(K)+b(\gamma(K)-1/2)\ge C+P_\gamma(K)(1-EY)\). For any \(L>0\), put
\[
\begin{aligned}
 \mathcal C={}&E[(1-q)(h^2-f^2+sP)-ba s^2P+P K_0/s - L(Y-1)]\\
 &+ B(Ef)^2+2 E(f-(Ef)p)^2-\frac{B(E qh)^2}{\Delta}
 -\left(|\bar h_q|\sqrt{\mathcal R}+\sqrt{\frac r{1-r}V_q(h)}\right)^2 .
\end{aligned}
\]
Then **\(\mathcal C\le L(1-EY)\)**. Thus any proof \(\mathcal C\ge0\) suffices for the desired comparison. It remains an integrated requirement, not a pointwise claim. Indeed subtract ordinary stability
\[
 E(1-q)f^2\ge B(E f)^2+2E(f-(Ef)p)^2-E|\nabla f|^2
\]
from (89.1), and add
\[
 E[(1-q)sP-ba s^2P+P K_0/s]=-E P'|\nabla s|^2
\]
from Simons. All derivatives of the tests cancel or are favorable. For piecewise smooth h,f,P interpret the expressions by Lipschitz approximation or the a.e. chain rule.

The pressure scalars can equivalently be written
\[
 B(E f)^2-\frac{B(E qh)^2}{\Delta}
 =X[(Ef)^2-\bar h_q^2]+\Lambda[\bar h_q^2/\Delta-(Ef)^2].
\]
This identity is useful when balancing the variance terms against angular corrections. A hybrid is valid too: split h into two components, using (89.1) on one and the localized T126 on the other; add gradient costs in \(P'\), paying the clipping error separately if exact sphere tangency is needed. The issue remaining even near the high-rank end is to bound the \(\mathcal R\) contribution by the angular savings without losing strict radial control. No tail or cutoff replacement is implied by (89.1).
**Internal check.** The coordinator independently checked the D-orthogonal trace decomposition, the Z-inverse Jensen/Schur step, and the signed tube/centered Simons bookkeeping. The unresolved term is the centered regression variance (mathcal R); the reduction does not give its absorption.
