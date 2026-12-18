# S98i. A quantitative lower bound on the exceptional surface measure

> **Under correction.** This historical derivation uses or inherits the uncorrected signed pressure rebate. The displayed threshold is not verified. [Normalization erratum](ERRATUM-SIGNED-NORMAL-PRESSURE-KERNEL.md).

Under the **finite dimension-free half-mass** reduction of B048–49, S98f and T122, any such winner with compact convex essential core in rank \(n=d+1\) would satisfy, on that core with probability-normalized Gaussian boundary expectation E,
\[
 \boxed{\quad \Pr(\kappa_{\max}^2>.10\,q)>10^{-11}d^{-3}. \quad}                 \tag{i.1}
\]
This is tiny but positive and uniform in d after the displayed scaling. It goes beyond nonemptiness of the bad set. It does not rule out a large exceptional region, nor apply the same hypothesis to an arbitrary fixed-dimensional minimizer. The core assumptions used below are smooth compact convex, centrally symmetric, ordinary even stable stationarity \(H=u-b\), \(u>2.72,\ 0<b<.06454,\ d\ge78\), mass \(1/2\), perimeter \(P\le1/\sqrt\pi\), and the zero-pressure width consequence \(P\ge p_{d+1} e^{-b^2/2}\), with \(p_{d+1}\) the modal \(\chi_{d+1}\) density.

## 1. An intrinsic gradient estimate

Here write \(t=|\mathbf x|^2,\ X=\mathbf x-u\nu,\ \mathscr D=\Delta-\nabla_X\) intrinsically on the hypersurface and on its tensor fields, \(q=|A|^2,\ s=\sqrt q,\ T=\nabla A,\ w=|T|^2\). We claim the pointwise bound
\[
                         w\le136 u^2(d+t).                                      \tag{i.2}
\]
The Bochner commutator gives \(\mathscr D w\ge -32u^2 w\). For detail, commuting \(\mathscr D\) with \(\nabla_k\) on A introduces the Bakry–Émery Ricci term on k, the term \(2\sum_i\mathcal R_{ik}\nabla_i A\), and \(\sum_i(\nabla_i\mathcal R_{ik}-X_i\mathcal R_{ik})A\), where \(\mathcal R_{ik}\) acts on the two tensor slots (curvature signs immaterial in the last two bounds). This follows by moving \(\nabla_k\) across the two covariant derivatives in a normal frame; the drift contributes \(\nabla X\) and the curvature contraction with X. Their respective norm bounds are
\[
 (1+q+bs)|T|,\qquad 4\sqrt2 q|T|,\qquad 4q|T|.
\]
Indeed \(\operatorname{Ric}_\gamma=I-A^2-bA\), and the Gauss curvature tensor has norm at most \(\sqrt2 q\). Its weighted divergence has norm at most \(2s|T|\): differentiate \(A_{ij}A_{k\ell}-A_{i\ell}A_{kj}\) in i and use \(\operatorname{div}_\gamma A=\nabla H-AX=0\). Each curvature action incurs at most a factor of two from the slots. Finally \(|\nabla(\mathscr D A)|=|\nabla((1-q)A-bA^2)|\le(1+3q+2bs)|T|\). Together these are \(<16u^2|T|\), as \(s\le H<u,\ u>2.72\). This proves the Bochner lower bound by the nonnegative Hessian square.

Set \(L=2u^2-q\in[u^2,2u^2]\). From \(\mathscr D u=H-uq,\ \nabla u=AX,\ \mathscr D t=2(d-t+bu)\) and \(\mathscr D q=2w+2q(1-q)-2b\operatorname{tr} A^3\),
\[
 \mathscr D L\le4u^2(1+t)-2w,\qquad
 \frac{\mathscr D t}{d+t}\le3,\qquad
 \frac{2\nabla L\cdot\nabla t}{d+t}\le20u^2+w.
\]
For the first use \(q+bs\le u^2\); for the last use \(|\nabla t|\le2\sqrt t,\ |\nabla L|\le4us\sqrt t+2s\sqrt w\) and Young. At a positive maximum of \(w/[L(d+t)]\),
\[
 -32u^2L\le \mathscr D L+L\mathscr D t/(d+t)+2\nabla L\cdot\nabla t/(d+t),
\]
hence \(w\le(68t+30)u^2\) there. Thus the quotient is at most 68 everywhere, proving (i.2).

## 2. Accounting for the failed curvature aperture

Use S98h notation, in particular \(x=s^{1/4},\ y=Ex,\ g=21.8,\ K=K(y),\ R^2=1+q\), and
\[
 F=s^{1/2}(1+.30Z),\quad
 J_*=.30Z(q-1)+b s[\chi+.30 Z\chi+2.40(w_5-\chi Z)] .
\]
Write \(D_A^2F\) for the matrix Hessian of F. On the whole surface homogeneity and Simons give
\(E x^2(q-1+J_*)=2E D_A^2F[T,T]\).
Use \(\bar\Phi=\sum a_i^2\Phi(s,a_i,b)\) for the signed normal bound in (g.3), without requiring a cap. Then
\[
 \mathcal L=
 \frac{\bar\Phi-1-f_y'(y)(x-y)}K+
 x^2(q-1+J_*)-gR^2(x-y)^2+
 g|\nabla x|^2-2D_A^2F[T,T]
\]
has \(E\mathcal L\ge0\), by (g.3) and ordinary stability of \(x-y\). In this formula \(f_y\) is defined in S98g §3.

Put \(D=\{\kappa_{\max}^2>.10 q\}\). On \(D^c\), the last two terms together are nonpositive by R131's pointwise Codazzi argument, and \(J_*\le J\). The signed bound V83 and all S98h scalar comparisons are pointwise with any \(0<y\le1\). They give
\[
                  \mathcal L\le -1.2\cdot10^{-5} b^2/K
                           \qquad\text{on }D^c .
\]
Indeed through \(x\le1.2\) the S98h proof works unchanged with \(\beta=.6986\) throughout \(N\), leaving \((.988/\sqrt2-.6986)/r>1.2\cdot10^{-5}\) in the \(b^2\) coefficient, since \(r<5/3\); the residual remains strictly larger in the far tail by S98h §3. As in S98g §4, the exterior volume bound and the modal width give \(E(1/R)<.748\); since \(1-1/R\le x\), \(y>.252\), so \(1/4\le K<8\).

Even on D, the explicit Hessian in R131 gives
\[
 g|\nabla x|^2-2D_A^2F[T,T]\le21s^{-3/2}w .
\]
Indeed \(g/16+1.1+1.5+56(.30)<21\) bounds the possible negative coefficients plus the gradient charge by Cauchy. Since \(s\ge H/\sqrt d>u/(2\sqrt d)\), a crude bound would introduce an extra factor \(2^{3/2}\); we retain \(H=u-b>.976u\), hence
\[
 21s^{-3/2}w\le 21\cdot136\cdot(.976)^{-3/2}d^{3/4}u^{1/2}(d+t)
 <2963\,d^{3/4}(d+t)^{5/4}.
\]
The other relevant terms are much smaller: \(\bar\Phi\le\sqrt2(1+\sqrt\pi b/2)e^{b^2/2}<1.50\) by discarding the gamma factor, \(|f'_y(y)|/K\le5\) by differentiation of K, and \(x^2(q-1+J_*)\le 1.3 s^{5/2}+3.7 b s^{3/2}\). Therefore, putting \(c_0=1.2\cdot10^{-5} b^2/8\), use \(E(\mathcal L+c_0)\ge c_0\); the integrand is nonpositive off D, and on D the added \(c_0\) and all the displayed smaller terms fit in the remaining coefficient margin \(3000-2963\). This gives
\[
 \frac{1.2\cdot10^{-5}}8 b^2
       \le3000\,d^{3/4} E[\mathbf1_D (d+t)^{5/4}].                        \tag{i.3}
\]
In particular this is a quantitative weighted exceptional-set bound prior to removal of the distant tails.

## 3. Removing Gaussian tails

For \(B(\tau)=E e^{\tau t}\), integrating the drift of the exponential and using \(bu\le.02 t+.053\) yields
\[
 (.98-2\tau) B'(\tau)\le(d+.053)B(\tau)\quad(0\le\tau\le1/4),
 \qquad B(1/4)\le(.98/.48)^{(d+.053)/2}<e^{.361d}.
\]
Consequently \(E[\mathbf1_D(d+t)^{5/4}]\le (5d)^{5/4}(\Pr(D)+e^{-.639d})\), by monotonicity of \((d+t)^{5/4}e^{-t/4}\) above \(4d\). On the other hand the assumed width and Stirling's upper bound give
\[
 b^2\ge2\log(\sqrt\pi\,p_{d+1})
 \ge1-d\log(1+1/d)-\frac1{3(d+1)}>\frac{.16}{d}.
\]
The last inequality uses the third-order log truncation and \(d\ge78\). Substitution into (i.3) gives
\(\Pr(D)+e^{-.639d}>1.069\cdot10^{-11}d^{-3}\).
Since \(d^3 e^{-.639d}<2\cdot10^{-16}\), this proves (i.1).
