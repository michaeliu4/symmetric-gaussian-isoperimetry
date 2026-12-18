# B061. The equal-height signed tilt is close to pressure at small-pressure hazard knots

Keep T133's hypothetical maximizing hazard knot \(m=\tau_{k,k+1}\) and pressure \(0<b\le.065\). Take the T131 exactly equal-height weights \(C\pm\gamma/2\) for the pressure radii of ranks k and k+1. Then
\[
     |\gamma/b-1|<.004,\qquad .56<C<.57.
\]
In particular the checked R163 angular inequality and the equal-height hypothesis of R164 apply in their norm window whenever the **local** angular mean is between the active ranks' angle nodes. We do not assert equality of heights at any other pair of angular nodes, nor the integrated comparison.

Write \(u=1/\sqrt k,\ v=1/\sqrt{k+1}\). By R139, \(b>b_{k+1}(m)>u\), so \(k\ge237\). For continuous rank parameter \(w\in[v,u]\) use R6's \(D(w,t),Z(w,t)\), \(t=\sqrt\pi(m-1/2)\), baselines \(B(w),A(w),\beta(w)\). The crossing lies between the two R6 stationary envelope masses. Thus, with \(t_\tau=\sqrt\pi(\tau_{k,k+1}-1/2)\), on \(B(w)\le t\le t_\tau\) we have
\[
 t-B(w)\le .31u^3+.343(u-v)\le .482u^3,\quad D>.97,\quad 0\le Z<.5u^3 .
\]
The strip is nonempty at every w because \(B\) increases and R139 proves \(t_\tau>B(u)\). For \(D>.97\) use \(A(w)\ge e^{-u^2/6}\), the differential inequality \(D_t\ge-w-2Z\), and \(Z_t=1/D\) up to a possible first contact, using \(u^2\le1/8\). To bound the pressure spread, continue \(|Z_w|\le.36\) from \(-Z_w=\beta<.343\) at the baseline: Q's derivatives give \(|D_{wt}|\le1+2(.36)=1.72\) and hence \(|D_w|\le.103u^3+1.72(.482)u^3<.933u^3\). Integrating \(Z_{wt}=-D_w/D^2\) gives \(|Z_w+\beta|<.479u^6<.001\), preserving the continuation. Integrate in w at \(t_\tau\); the two actual pressures at that mass differ by at most \(1.72(u-v)\le .86u^3\).

Let \(m_i(b)\) denote the rank-i ball mass at pressure b. As in T131,
\(m_k(b)<m<m_{k+1}(b)\). Each pressure intercept \(j_i(m_i)+b(m_i-1/2)\) lies above \(j_i(m)+b(m-1/2)\) by the integral of the pressure deviation between these two masses. Its excess is at most \(|m_i-m|\,|b_i(m)-b|\) by monotonicity of the candidate pressures. The two central baseline values at m coincide. Subtract the two intercepts and divide by \(m_{k+1}-m_k\) as in T131 to get
\[
 |\gamma-b|\le b_k(m)-b_{k+1}(m)\le .86u^3 <.004b .
\]

At either pressure radius \(R_i\), \(0<R_i-\sqrt{i-1}\le b\). The chi density has log loss at most \(b^2\) from the mode (its log second derivative in radius is between \(-2\) and \(-1\) to the right of the mode). The mode height \(p_i\) lies between \(1/\sqrt\pi\) and \((1/\sqrt\pi)e^{1/[12(i-1)]}<.5644\) by the G122 telescope. Both nodal masses are above half, as \(b>u\) implies each radius is above its \(\sqrt i\) baseline. Since the median is above the mode, \(m_i(b)-1/2\le p_i b\). Now \(C=j_i(m_i)+\gamma(m_i-1/2)\) gives the asserted bounds, with lower estimate \(c e^{-.065^2}>.56\) and upper estimate \(.5644+1.004(.065)^2(.5644)<.57\).

This proves only the actual tilt parameters in the small-pressure maximizing-knot aperture. R164's local radial identity still needs a spatial gradient/radial comparison and dispatch away from its two angular bins.
