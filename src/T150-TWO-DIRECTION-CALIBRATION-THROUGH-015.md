# T150. Two-direction pressure calibration through b=.15

**Scope.** Assume the T133 maximizing paired-hazard knot setting with \(.10\le b\le.15\), the convex smooth compact centrally symmetric essential stationary factor and its ordinary even stability. Use T149 notation and V117–119, writing here \(m=Es,\ H_0=E(1+s)(s-1)^2,\ k_0=EK/b^2,\ h_0=H_0/b^2\); \(k_0\) is **not** the knot index k. We use T149's \(y_0=a/b\) and \(y=L:\alpha\). The following is a necessary integrated price, not a proof that all scalar and derivative tests supply these prices. It needs no pointwise upper cutoff on the spectrum.

Write \(I_*=[1/\sqrt k,1/\sqrt{k-1}]=[\ell_*,v_*]\). Then \(45\le k\le100,\ .099<\ell_*<v_*<.151,\ v_*-\ell_*<.0017\), by R139 and S98s: \(1/\sqrt k<b\le(1+.413/k)/\sqrt k\). Also \(x\ge b/2\) by R27. Put
\[
 S=S(x)>0,\quad S^2+bx S=1,\quad
 \mathcal D=(1+s)(s-S)^2,\quad
 \chi=\operatorname{clip}(x,I_*),\quad h=x-\chi,\quad
 \mathcal T=\min(.02(s-1)_+^4,.11s).
\]
Then
\[
 \boxed{\quad .49^2\Lambda\le E\mathscr P,\qquad
 \mathscr P=(W+.012)G+.006K+.003\mathcal D+c_h h^2+\mathcal T .\quad}       \tag{150.1}
\]
Here \(c_h=.135\) on \(x\le.50\), \(.19\) otherwise. Write \(W=w_0\mathcal B_\theta\) where
\(\mathcal B_\theta=(2/(1+q))^{5/2}\) for \(s\le1\), and \(s^{-5}e^{\theta(1-1/q)}\) for \(s>1\). The **same weights at all radii** are used. Take the first applicable row. The w,θ prices are those of R193–197, with nothing from those proofs needed here beyond the choice of numbers. Column j is for the proof only.
\[
\begin{array}{c|rrr}
 x\le & w_0 &\theta & j\\\hline
 .152&.700&1&0\\
 .180&.700&.92&0\\
 .200&.685&.86&0\\
 .220&.655&.84&0\\
 .240&.605&.90&.024\\
 .270&.545&.89&.046\\
 .300&.505&.90&.078\\
 .350&.455&.87&.109\\
 .400&.409&.80&.158\\
 .450&.366&.74&.204\\
 .500&.323&.68&.249\\
 .550&.100&.30&.292\\
 .600&.100&.30&.335\\
 1/\sqrt2&.100&.30&.379\\
 1&0&0&.475
\end{array}
\]

## 1. Moment inputs, and the signed trace reward

If \(\Lambda=0\) there is nothing to show, so choose the maximizing L in T149 with \(d_*=.460,\ c=L:Z,\ t=1+r^2=\operatorname{tr}(LDL^\top)/(.460b),\ r\ge0\). Put \(u=\sqrt T\), **a scalar, not the old support function**, \(l=1.091\). By V117–119,
\[
\begin{gathered}
 k_0\le T<.413,\quad L_0\le lT,\quad h_0<.600,\qquad
 h_0\le L_0+.033+\sqrt{L_0(T-k_0)/.9775},\\
 y_0\in[.5,1],\quad y_0\le 1.013-T/1.82,\quad
 \lambda^2<1.38,\quad Q>.9708,\quad m>.978,\\
 \zeta=Es^3x<1.167 b,\quad Eq x^2<1.89 b^2,\quad
 Z\prec.159 I,\quad Z\prec.55 M,\quad M\succ .4902 b I,\quad D\succ.460 b I.
\end{gathered}                                                            \tag{150.2}
\]
Here the y bound is V118's \(T\le1.82(1-y_0)+.022\). For \(\mu=Eqx/Q\), V117 gives
\[
 \mu/b\le (1.167+.15\sqrt{.6\cdot1.89/2})/.9708<1.32.
\]
Expanding \(x^3\) at \(\mu\) gives \(Eqx^3\le Q\mu^3+(1+2\mu)Eq(x-\mu)^2\). Thus V117 (117.2),(117.6) give \(j_{\rm Jac}=J(sx,sx)/b^2\le1.28 k_0+.173 h_0+.066\). In particular T149's trace reward satisfies
\[
 b^{-1} E\Gamma:Y\ge T-b\sqrt{L_0 j_{\rm Jac}}-B L_0
 \ge T_c:=.775 T-.0075.                                                \tag{150.3}
\]
Indeed \([(.225-.0225l)T+.0075]^2-.0225 lT(1.28T+.1698)\) has positive leading coefficient and negative discriminant.

## 2. Reset and price of a direction

Use the T146 reset \(g=\chi S,\ \tau=Esg/m\). Its remainder now obeys
\[
 |E s(g-\tau)y|^2\le .58 E y^2\, E[.006K+.00012\mathcal D] .
                                                                            \tag{150.4}
\]
For details, \(S\ge.927\), \(|g'|\le1\) on \(I_*\) and \(\le.0114\) outside, \(\operatorname{osc}g\le.0131\). As in T146 split at \(s=.5\), using \(V\le4/27\), to obtain \(Es^3 V\le2 EG+.10 E\mathcal D\). The clipped angular identity in T146 §2, V93 and the ground identity give
\[
 1.8125 E q(g-\tau)^2\le
 [.0051(1+.186)+(4/3)\cdot.0114^2]EK+
 [.0051\cdot.015+.15\cdot.0131^2] E\mathcal D,
\]
using \(s^3\le1.25 q+\mathcal D\). Compare the two coefficients separately to obtain (150.4).

Use \(J=(\arcsin(\min(x,.71)^{1/3})-.624)_+\). We have
\[
             J\ge j,\qquad E qJ^2\le(EK+.083 H_0)/1.8125.
\]
Indeed the unshifted truncated angle is bounded above by its tangent at .198: it is concave up to \(x=(2/3)^{3/2}\), convex from there to .71 where its value is below 1.102 and the tangent exceeds 1.24, and constant thereafter. It has oscillation \(<.73\) by \(x\ge.05\), and satisfies \(q|\nabla \mathrm{angle}|^2\le K\), since \(q|\nabla x|^2\le 9(x^{4/3}-x^2)K\). Its q-mean is at most its value at \(\mu<.198\), below .624. Apply the ground identity to the s-centered angle and use the optimal q-center, as in T146. Column j follows from the lower endpoints (including .707 in the last row), directly by alternating sine series through degrees 11 and 13.

For any matrix P, even spatially varying, put
\[
 \begin{aligned}
 D_0&=1.46+1.98(q-1)+7.5(s-1)^2(s+1)+22qJ^2,\quad w=D_0+22G,\\
 \mathscr S&=(W+.012)G+c_h h^2+\mathcal T+.00288\mathcal D.
 \end{aligned}
\]
Then
\[
 |\Gamma:P+[q h+s\chi(s-S)](P:\alpha)|^2
 \le [w|P|^2+16q(P:\alpha)^2]\,\mathscr S .                               \tag{150.5}
\]
To verify this, put \(D_1=(1+s)(D_0+16q)-(.152^2/.00288)q\). Both D's are positive. By the orthogonal split in T146 §3 and Cauchy, it suffices to show
\[
  \frac{G}{D_0+22G}+\frac{q^2 h^2(1+s)}{D_1}
       \le(W+.012)G+c_h h^2+\mathcal T.
\]
Maximize the difference of the G terms over \(G\ge0\). Thus, lowering J to j, we only require
\[
      A=(W+.012)D_0,\quad B_1=22[c_h h^2+\mathcal T-q^2 h^2(1+s)/D_1],
      \qquad B_1\ge0,\quad\sqrt A+\sqrt{B_1}\ge1 .
\]
Both quantities increase with J. For the last sign take either \(A+B_1-1\ge0\) or \(4A B_1-(A+B_1-1)^2\ge0\); B₁ is affine in \(h^2\), so check only its two endpoint values.

Here are explicit details of an exact univariate sign check. Replace the last irrational cut by the overlapping .708,.707; at angular endpoints \(x_0,x_1\) take \(|h|\) endpoints \(\max(0,x_0-.151),x_1-.099\), using .100 instead at the upper extreme of row 1 (there \(x\ge b/2\), \(\ell_*<b\)). Use the lower rational W from T146 §3, with denominator \(P_w=(1+q)^2(3+q)\) below one and \(P_w=s^9\) above, numerator \(16w_0\) and \(w_0[q^2+\theta q(q-1)+\theta^2(q-1)^2/2]\), respectively. For \(s\ge1\) check both tail branches, otherwise use zero. Clear the three signs by \(D_1,\ P_w D_1,\ (P_wD_1)^2\) respectively, testing nonnegative Bernstein coefficients of degrees \(12,20,40\) on intervals cut at \(0,1,2,4,6\) (ordinary powers of \(s-6\) after 6); the two D signs use degree 12. Bisect the finite intervals only when a direct check does not yet certify the first sign and one of the other two. Maximum depths by row are
\[
                 0,0,0,3,3,4,4,2,2,2,0,1,1,0,0.
\]
This verifies (150.5); the attached script is a reproduction of the two indicated one-variable polynomial arguments.

## 3. Angular concentration

In this section take \(u=\sqrt T\) on \([.12,.643]\); if the actual u is smaller, use \(u=.12\) in the upper bounds of this section. Define
\[
 \begin{aligned}
 n&=.00020+.0511u^2,\quad n_1=.227u+.0042,\quad t_1=1+r^2/2,\\
 m_1&=.034,\quad g_1=.071,\quad c_1=.023,\quad
 N_1=m_1^2t+g_1^2(r^2+c_1)+m_1g_1[.38t+(r^2+c_1)/.38],\\
 \mathcal Y_1&=1.03\{n+N_1+2n_1[m_1 t_1+g_1(r+.152)]+.00067t\}.
 \end{aligned}
\]
Then
\[
                     E q y^2\le\mathcal Y_1,\qquad E y^2\le1.6\mathcal Y_1+.036 .
\]
Indeed for \(W_0=\alpha+x\nu\nu^\top,\ C_0=EsW_0/m\), V118 gives
\[
 N=Eq|W_0-C_0|^2\le(3.574 k_0+.4665 h_0)b^2/1.8125\le n\le n_1^2
\]
by completing the square in \(\sqrt{T-k_0}\) via (150.2). Put \(\rho=.4902 b\). From \(D\succeq.9175 M\), \(Z=Eq\nu\nu^\top\), \(E\nu\nu^\top\preceq Z/.9175\) by T125, we get
\[
 \begin{split}
 \operatorname{tr}LZL^\top&\le .55\cdot.460 b t/.9175<.0414t,\\
 |L(M-\rho I)|^2&\le\sqrt{.159}\cdot(.460 b/.9175)(r^2+c_1),\\
 |L E(sx\nu\nu^\top)|^2&\le1.89 b^2\cdot .0414t/.9175 .
 \end{split}
\]
Use \(mC_0=M+E(sx\nu\nu^\top)\), splitting off \(\rho I\). As in T146 §1,
\[
 \|s L C_0\nu\|_2\le \frac{\rho\sqrt{.0414t}
 +\sqrt{.159}(|L(M-\rho I)|+|L E(sx\nu\nu^\top)|)}{.978}
 \le m_1\sqrt t+g_1\sqrt{r^2+c_1}\le\sqrt{N_1}.
\]
Further \(c^2\le .460 b t\zeta/.9175<.115^2t\) by T149. The right tangent projection and q-centering in T146 give
\[
 \begin{split}
 \|s(y-L:C_0)\|_2&\le\sqrt N+\|s L C_0\nu\|_2,\qquad
 |Eqy|\le b c+\sqrt{H_0 E q y^2},\\
 (1-2H_0/Q)E q y^2&\le(\sqrt N+\|s L C_0\nu\|_2)^2+2b^2 c^2/Q .
 \end{split}
\]
This implies the claimed bound by expanding and using \(\sqrt t\le t_1,\ \sqrt{r^2+c_1}\le r+.152\) in the cross term, and \(1/(1-2H_0/Q)<1.03\). Use \(1\le1.6q+(8/3)(s-1)^2(1+s)\) for the unweighted bound, since \(|y|\le1\).

## 4. Integration: completing the trace cost against the spectral floor

Use \(R_0,R_1,R_2\) from T149 §3 with \(R_{\rm rem}=.58 E y^2\) and \(v=16\) there. Write
\[
 \begin{gathered}
 A_0=22/1.8125+.62\cdot22,\qquad C_1=7.5+22\cdot .083/1.8125,\\
 P_0=.0225\{.033 C_1+[A_0+l C_1+1.12 C_1^2/(4A_0)]u^2\},\\
 R_0'\,=1.46-1.98\cdot.005+P_0+16\mathcal Y_1+.58(1.6\mathcal Y_1+.036).
 \end{gathered}
\]
Indeed, setting \(w_2=w-1.46q-.52(q-1)\), one has
\(Ew_2\le b^2(A_0 k_0+C_1 h_0)\le P_0\)
by V93, the J bound and completing the same square as for N (\(l/.9775<1.12\)). Since \(X\ge B\ge.005\), this proves \(R_0\le R_0'\).

With \(v_*'=\sqrt{y_0/.460-\lambda^2}\), define
\[
 \begin{split}
 C_2&=.117\cdot1.44[(2.6\mathcal Y_1+.036)/.76+.19]+.0054t_1,\\
 R_1'&=1.46[.036t_1+.111u(\mathcal Y_1/.47+.1175)]+.52C_2+1.175 P_0,\\
 R_2'&=1.46[(1.013-u^2/1.82)/.460-.9555]+.52\cdot1.38\cdot .083+1.38 P_0.
 \end{split}
\]
In the rest of this paragraph \(u\ge.12\) is actual. The required estimates are
\[
 R_1\le R_1'+1.46r v_*',\qquad R_2\le R_2'-1.46(v_*')^2 .
\]
To check the first use the exact T149 §2 identities. The trace contribution from \(1.46q+.52(q-1)\) is \((1.46Q-.52X)(-a\operatorname{tr}L)\le1.46r v_*'\). The other terms from \(1.46q\) are at most
\(1.46[(b+a)c+\sqrt{\Lambda E q y^2/2}]\), covered by the first bracket of \(R_1'\) using \(\sqrt{L_0}\le1.045u\). For the remaining .52 term we use
\[
 \begin{split}
 |E(q-1)(zy+a\nu^\top L\nu)|&\le
 \sqrt{H_0}\,\lambda\sqrt{E(1+s)y^2}
   +a\sqrt{H_0\,E(1+s)|L\nu|^2}\ \le C_2.
 \end{split}
\]
In fact \(E(1+s)y^2\le1.5(2.6\mathcal Y_1+.036)\) by \(2s\le1+q\); use \(\sqrt{v}\le v/.76+.19\) there. The other normal moment is bounded by \(2.19\cdot.0414 t\) by Cauchy and the two normal covariance bounds. Finally \(|Y|\le1.175\) prices \(w_2\). For \(R_2\) use \(E q |Y|^2\le\lambda^2-(1-B)^2\), \((1-B)^2>.9555\), \(E(q-1)_+\le\sqrt{H_0/2}<.083\), and (150.2).

The essential step is now
\[
  R_0+2\sqrt{L_0}R_1+L_0R_2
  \le R_0'+2\cdot1.045u R_1'+l u^2 R_2'+1.462r^2 .                      \tag{150.6}
\]
Indeed \(2\sqrt{L_0}r v_*'-L_0(v_*')^2\le r^2\). This uses the same trace fluctuation in both terms; taking separate worst possible traces is less effective.

By \(\tau\le.152\), \((1-b\tau)^2\cdot.460/\Delta>.449\) (bound \(\Delta\le1-.9854 b^2\) and use \(b=.15\), by differentiation). Thus for \(u\ge.12\) the squared bracket in T149 §3 with \(\eta=1\) is bounded below by
\[
                       .449t+2\cdot.67 T_c(.956+.29r)+T_c^2,
\]
using \(T_c>0,\ \sqrt t\ge.956+.29r\).
The RHS of (150.6) minus this lower bound divided by \(.49^2\) is a quadratic \(A_0'+A_1'r+A_2'r^2\) in \(r\). Check \((-A_0',-A_2',4A_0'A_2'-(A_1')^2)\) by degree-16 Bernstein on the first two intervals below and replace the third test by \(-A_1'\) on the last. The three coefficient minima exceed
\[
 \begin{array}{c|ccc}
 [.12,.40]&.0724&.0755&.0192\\
 [.40,.55]&.0314&.0425&.0040\\
 [.55,.643]&.0317&.0214&.0371
 \end{array}
\]
This proves strict negativity for all \(r\ge0\). For \(u<.12\) take \(\eta=0\), and just use \(R_0'\) evaluated at \(u=.12\): after subtracting \(.449t/.49^2\) the coefficients are below \(-.263,.078,-1.604\) in ascending order, also strictly negative. Applying T149 §3 proves (150.1). No angular, height, radial or support price beyond those displayed is paid by this argument.
