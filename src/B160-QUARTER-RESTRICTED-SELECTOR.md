# B160. Conditional quarter-pressure payment at moderate dilation and small defect

Under the actual T133 maximizing-contact hypotheses in B154, B157 and B159, set \(L=\Lambda/b^2\), \(\ell=L/T\). If
\[
    L\ge.10,\qquad T\le.150,\qquad \ell\ge.375,
\]
one of rows 0 and 1 of T169 provides the integrated signed payment
\[
     .2401\Lambda\le E[\mathscr B+.012G+.006K+.003\mathcal D].
\]
Here use T169's row coefficients, with the **quarter-pressure B154 denominator** \(28+8.8(s-4)_+-.0625/[.00288(1+s)]\). The claim is exclusively about the integrated payment, not the availability of the local spatial/derivative reserves or the pressure strip. Together with G196a the case \(\ell<.375\) already has its separate integrated option. We do not claim the same six-row estimates exhaust larger \(T\).

## Transfer of the directional calculation

Follow T170's affine perturbation and signed ordinary-stability pairing. The B154 reset replaces \(1.89\) by \(2.37\), hence the centered variance coefficient \(30.16\) becomes \(30.702\) and the radial remainder \(8.8\) becomes \(11.021\) (the main denominator still contains \(8.8(s-4)_+\)). The radial ledger remains one .003 split between .00288 and .00012. The coefficient of \(EG/b^2\) in the compensated Jacobi bound is \(8/3\); thus use \(u_*=(8/3)/(\phi\gamma)\), exactly canceling the single \(\phi G\). Since \(H_*/T\le \ell+r\sqrt{\ell/.9375}\) with \(r=\sqrt{(T-k_{\rm der})/T}\), B154 supplies
\[
 j/T\le 2.148+.278667(\ell+r\sqrt{\ell/.9375})-.642r^2-(8/3)EG/(b^2 T).
\]

Use B159's \(\alpha_0=.4815\), \(\rho=.4628-.110T\), \(d_T=.4616-.107T\), and \(h_0=.674\) in T170 §§2–5. The directional upper factor is \(1.225\); the lower multiplier is \(1.1424\) by B157. In the \(1/t\) estimate use the paired factor \(1.303\ell\) and constant \(d_T-.324531\). Now \(\rho-d_T\le.0012\), and \(\Delta\le1-1.9339B\). The exact decomposition with
\(\xi^2=\mathrm{tr}\,P(M/b-\alpha_0 I)P^\top\) gives
\[
 |P|^2\le F_0-(.674/.4616)\xi^2,\quad
 U_{\rm slot}\le(\alpha_0-d_-)F_0+.297\xi^2 .
\]
The subtraction in the projected normal columns has coefficient at least \(W_-(.674/.4616)+.2969w_*\) before the old factor \(1/(2\gamma)\): the exact coefficient \(1-\alpha_0(.674)/.4616\) lies between .2969 and .297. Keep \(U_{\rm slot}\)'s favorable constant contribution \(w_*(.0199+.107T_-)\) in T170 §5.

## Moments and signs

By B157, at each box \(Y\le .99-\max\{T_-/3.100,\max(.10,T_-\ell_-)/1.432\}\). Use \(b\le.246,\ Q>.9339,\ \|Z\|<.300,\ Z\preceq.744M,\ S\preceq Z/.8169\), and \(\mu=E(sx)<.382\) by S98zzl's \(Eqx^2/b^2<2.4\). All versions of \(1-B\) in the radial variance use the safe .9375. In the common normal-column theorem of G170 use \(b(3+Esx^2/m)<.840\), from \(m>.923\) and \(Esx^2\le b\sqrt{2.4}\); its curvature coefficient remains 2.611. The normal moment denominator is \(2-1.25(.246)=1.6925\). The angular variance projection uses .246 in front of \(H_*\) and the same \(4/3\) curvature coefficient. The reset center is \(E(s\chi S)/m\le .25\). Otherwise use T170's centered normal square, mixed completion, and separate concavity in \(\sqrt{T},\sqrt\ell\) with these constants. The minimum on each \(T,\ell\) box is at its endpoints; the possible interior radial maximum is handled by the exact clamped quadratic vertex as in T170.

The companion specifies seven fixed witnesses and performs directed \(10^{-16}\) interval checks. The three minimum margins (surplus, amplitude, and normal square denominator) exceed .0004626, .0001971 and .261877 respectively. No optimization is needed to check these witnesses. A floating diagnostic on the same inequalities first becomes inconclusive outside this small-defect range; the accompanying draft is not an obstruction to the theorem or to a better integrated test.
