# B142. A sharper Gaussian witness bound from the innermost remaining knot

**Claim.** Under B135 and the corrected V150 radial comparison, every positive maximizing T133 contact has essential rank \(n\le71\). The independent prescribed-dimensional value conjecture is therefore equivalent to its dimension-71 instance, as in B141. This does not assert the value there or a classification of all optimizers. The proof is a short refinement of S98zzb, not a new pressure-strip exclusion.

## 1. The inverse-radius ratio along an equal exterior hazard

At a fixed actual knot exterior ratio \(D\), let \(x(b)\) solve the T133 equation
\[
 D(x,b)=\int_0^\infty e^{-bt-t^2/2-(1-bx)I_x(t)}\,dt=D,\qquad
 I_x(t)=\int_0^t\frac{r}{1+xr}\,dr.
\]
Between the two candidate endpoint pressures \(b_{k+1}(\tau)<b_k(\tau)\), the increasing solution has \(x\le b\) by the candidate endpoint bounds \(R_k>\sqrt{k}\), \(b_{k+1}>1/\sqrt{k}\) (S98s/T133). In the pressure range \(b\le.235\), \(D_b+D_x<0\). Indeed, the combined derivative integrates
\(-t+(x+b)I_x(t)+(1-bx)A_x(t)\), with \(A_x(t)=\int_0^t r^2/(1+xr)^2\,dr\). Drop denominators in \(I_x,A_x\). Under the probability proportional to \(t e^{-t^2/2}\), tilting by the positive decreasing factor \(e^{-bt-(1-bx)I_x(t)}\) shrinks the first two moments. Their original values are \(\sqrt{\pi/2}\) and 2. Hence the derivative divided by the positive weighted first moment is at most
\(-1+.235\sqrt{\pi/2}+2/3<0\).
As \(D_x>0\), this gives \(dx/db>1\) and \(d(x/b)/db>0\). Therefore
\[
                      \frac{x}{b}\ \ge\ \frac{1}{R_{k+1}(\tau)^2-k}.
\]
For \(k=25\), the tie mass lies strictly in \((.538138,.538140)\) and its two pressures are contained in \((.20046,.20180)\), with \(x/b>.9778\). The companion terminating rational calculation brackets the four chi radii at these two masses and evaluates the density differences, which have opposite signs with margins \(>1.21\cdot10^{-9}\), \(>1.32\cdot10^{-9}\). It uses the alternating series for the normalizing integrals, not a search over bodies. For the other knots retain S98zza's \(x/b\ge1-.913b^2\).

## 2. Four elementary pressure boxes

Assume \(n\ge72\). R27 forces \(b\le2/\sqrt{73}<.235\), while B135 and V150 give \(b>.20\) and \(9\le k\le25\). By S98s the four sufficient boxes \([b_0,p_0]\) are \([.20046,.20180]\) (rank tie 25/26), \([.20412,.208]\) (24/25), \([.20850,.22]\) (all remaining below .22), and \([.22,.235]\). In boxes 1–3 use R165, with \(L\le lT,\ l=1/[(1-p^4)(1-.85p)]\) by R162, rounded upward; use R166 in box 4. Write \(B_+=(2+p^2L_+)/73\), \(a_+=(2/b_0+b_0L_+)/73\) bounding \(B,a\) by S80, with \(L_+=.557\) or \(.740\) respectively. The former bound gives the stronger boxwise \(Q>1-B_+-p^2L_+\) and the second moment gives \(m^2>Q_{\min}-p^2 v_+\); \(v_+=.609\) in boxes 1–3.

Use S98zzb's paired-square bound (A.2) but define \(C(r)\) by its exact unrounded quadratic with the boxwise constants. Its minimum \(f\) is computed directly. The same two-square price gives \(D_*\ge C(r)T\). In §2 of S98zzb, use the actual pressure endpoint \(p\) in \(\sqrt j\), its denominator \(2-1.25p\), and \(\mu_+/\sqrt{1-p^2}\) for the slope in \(r\). The square test at \(D=.62\kappa\) gives \(j\le j_+ T\). This choice of \(D\) still maximizes the upper bound for \(j_B\) because the derivative of the squared upper bound for \(j\) in \(D\) is at least \(4/(2-1.25p)>2\). Thus \(j_B\le(1+j_+)T+B_+ V\).

For checking the centered curvature variance \(V\), \( |C_A|^2\le1+1.82p^2\) by Jensen, \(Q\le1-B,\ B\ge b^2/2\), and \(E\theta^2<2.32b^2\). The bound \(a\operatorname{tr}C_A>1-p^2/(4m^2)\) from S98zzb is unchanged. Use
\[
 na^2\le \min(1.394+a_+^2,\ 72a_+^2),\qquad
 \operatorname{tr}C_A/n\le1/\sqrt{72(1-B_+)}+p\sqrt{2.32}/72.
\]
The second term in the first bound uses monotonicity of \(n/(n+1)^2\) for \(n\ge72\); the trace bound uses \((n-1)a^2\ge1-B\) and \(E\theta\le p\sqrt{2.32}\). Inserting these in (161.2) gives \(V\le V_+ T\) with \(V_+=3.86,4.08,4.12\) respectively. In detail with \(M_0=1+1.82p^2,\ v_0\) a bound for \(|C_A^\circ|\), and \(u_0\) a trace bound, the right side of the test at \(V=V_+ T\), divided by T, is at most
\[
 J_B+M_0 l+2v_0\sqrt{lJ_B}+2u_0(p l+\sqrt{l j_+}),\quad J_B=1+j_++B_+ V_+ .
\]
Its slope beyond that point is less than 2. The companion code checks each bound, including both zero-defect limits.

Use the shifted cubic of S98zzb §3 with the boxwise \(c\), \(g=1/(2+B_++p^2 L_+)\), replacing \(4.10\) by \(V_+\) and \(74\) by \(71\) in the quadratic bound on y. In box 4 just use the S80 trace and \(D_*\le(2y-1)(1-B)+BL\). The resulting ceilings on \(y,D_*\), and lower bounds on \(\delta=x/b-y\), are
\[
 (y_+,D_+,\delta_0)=(.6506,.2276,.3272),\ (.6350,.2130,.3254),\
 (.6155,.1910,.3403),\ (.57620,.1695,.3733).
\]
Use the same moment estimate \(h\le H(r)T+h_0\), with \(h_0=.024,.026,.027,.029\) respectively; here \(T\le D_+/f\). All of these checks use rational endpoints, with square roots bounded by directed integer squaring.

## 3. Keep the favorable signed term

In S98zy §2 the signed cancellation leaves \(-a\Lambda(1-\nu B)/(1-B)\) inside the bracket multiplying \(f_1\), discarded there and in S98zzb. Retain it. Since \(0\le\nu<.23,\ y=a/b\ge1/2\), its contribution after dividing by b is at most \(-f_1 b_0^2 L/2\). Thus in the upper estimate (B.1) use the same first bracket, then add \(b(.183L+.173h)-f_1 b_0^2L/2\). The original tail bound still applies since \(a\le a_+\) gives both \(.812/3+2a/27<.288\) and \(.138+.252a<.173\). The S98zy gamma bound verifies the same tangent sign up to \(p=.235\) with the reduced upper a in that box. As in S98zza (A.6) use the Jensen estimates for \(f_1,\beta\) and the half second derivative separately at pressure p and at \(a_+\); their rounded values are in the companion code.

Now repeat S98zzb §5. The substitution of the boxwise lower \(f_*\) for \(f_1\) is safe even *before* the favorable term, by the checked comparison of coefficients. The combined L-price \(.183p-f_* b_0^2/2\) is positive. Use the same \(\widehat P\) there with the displayed constants; its L coefficient is positive. Taking only \(\nu=0,.23\) by affinity yields the eight strictly positive quadratics in the exact output. The smallest minimum exceeds \(.0004862\), in box 1 at \(\nu=.23\). Therefore \(n\ge72\) is impossible. No high-pressure trial-gradient assumption and no pointwise angular comparison enter this rank result.

**Review state.** Coordinator derived the ratio monotonicity and replayed both exact arithmetic scripts. Rank and Reflections independently cold-read the proof and replayed both exact scripts; they confirmed the ratio monotonicity, pressure apertures, shifted cubic, signed tangent residual, and all endpoint inequalities. The witness conclusion concerns value only.
