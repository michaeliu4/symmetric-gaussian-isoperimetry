# S-OPTION-23. The dimension discount is already paid in the normal regression

**Alternate entry, not a terminal exclusion.** Take the S-OPTION-22 hypotheses on a smooth compact T133/T240 positive maximizing contact, now \(.18\le b\le B=.22\). Use ordinary even stability. Then by S22, R262-odd-gap, T262 and the identities below,
\[
 D<.427,\quad\gamma<.89,\quad t<.771,\quad\lambda<.539,\quad
 1-y>.367\gamma D,\quad\kappa<1.592.
\]
Here \(a=1/Eu,\ y=a/b,\ D=da^2+ab-1,\ \epsilon=b^2D,\ \kappa=c/\epsilon,\ \lambda=\Lambda/\epsilon,\ \gamma=\Gamma/\epsilon,\ t=T/D\). Consequently **with T263 row 1** also \(y>.675,\ d\le95,\ \kappa<1.22\). This passes to the next contraction, not to any rigidity claim. We use the pressure-independent arguments of S10,11,13,16 (S-OPTION numbering), G302/306, R255, T134–5, T213, T223/246. No terminal estimates at smaller pressures are imported.

## 1. One effective normal loss

Use \(F=M+bN,\ C_0=N-F\Sigma^{-1}F,\ c=\mathrm{tr}C_0,\ U=\Sigma^{-1/2}F\Sigma^{-1/2},\ W=F^{-1/2}NF^{-1/2},\ G=NF^{-1}-aI\). By S22, \(d\le123,\|N\|\le.56,\ \|\Sigma\|\le K=1.013,\ \|\Sigma^{-1}\|\le 2.273,\ \|U\|\le1.13\); the last by \(N\succeq F\Sigma^{-1}F\). Set \(\sigma=.30\) for \(d\le95\), \(.23\) otherwise. T213 and R262 give
\[
 {\cal R}=Z-N+bNF^{-1}N\succeq\sigma C_0,\qquad
 \gamma-\lambda\ge .30 k,\qquad k=(\sigma/.30)\kappa .
\]
The distinction between k and \(\kappa\) disappears at the end.

**Key point.** For any current bounds \(D\le D_0,\ k\le k_0,\ D_0\ge.41\), put \(e=B^2 k_0,\ c_*=D_0e\). Then
\[
               yc\le eD,\qquad c/b\le c_* /B,\qquad c\le c_*.
\]
Indeed R27 gives \((d+2)b^2y\le 2+\Lambda\le 2+B^2(1.12)\), so \(1+D\le y(2+\Lambda)\). If \(d\ge96\), these imply \(y<.647,\ b<.208,\ D<.330\) by \(y\ge1/2,\ b\ge.18\) and \(1+D\le(2+B^2 1.12)^2/(98 b^2)\). Thus \(y<.23/.30\) and \(bD(.30/.23)<.090<B(.41)\). This absorbs the weaker gap without a second iteration or a rank chart.

For the initial ceiling \(W\preceq1.40I\), use \(Z\preceq1.58M\) and normalize \({\cal R}\succeq.23 C_0\) by \(F^{-1/2}\):
\[
 (1.58-W)(I-bW)\succeq .23(W-H),\qquad H=(F^{-1}-W+bI)^{-1}
 \preceq[(1/.56-1)W+bI]^{-1}.
\]
Here \(W\preceq.56 F^{-1}\); all inverses are positive. A top eigenvalue in \([1.40,1.58]\) is impossible already at \(b=.18\), as the scalar left minus right at 1.40 is below \(-.0076\).

## 2. A translated pencil with the same exterior test

Take \(g\) with \(1-[2+B^2(2+L)]g+3B^2g^2>0\), \(L\le1.12\) initially, then \(L\le\lambda_0D_0\). As in S11, \(U,W\succeq gbI\). Write \(I(f)=\mathrm{tr}\Sigma f(U)\). S10 (3), keeping the actual y, gives
\[
 \gamma-g+(2-g)e\ \ge\ \gamma-g+(2y-g)c/D\ \ge\
 \delta=\frac{I((x-gb)(x-a)^2)}{bD}
 \ \ge\ \frac{(g-e)^2D}{y-g(1+D)}.                              \tag{1}
\]
Here the last comparison is used when \(g>e\); it follows by \(I((x-gb)(x-a))=gD/y-c\).

After the initial row set \(r=\gamma_0-g+(2-g)e\), with current bounds \(\gamma\le\gamma_0,\ 1-y>\ell_0\gamma D\). Use \(\omega>0,\rho>B(1+\omega)\) satisfying
\[
 2(g-e)\omega+(g+\ell_0\gamma_0)\omega^2>r,\quad \ell_0\omega^2<1,
 \qquad
 (\rho-gB)(\rho-B(1+\omega))^2>
 (1+\rho^2-.18\rho)B(1-g)\omega^2/(1-c_*).
\]
As in R254, expand the square, using \(yc\le eD\), to obtain
\(I[(x-gb)(x-a-a\omega)^2]\le b(1-g)\omega^2\).
Thus \(\|U\|\le\rho\): the top summand suffices, by
\(\Sigma^{-1}\preceq(I+U^2-bU)/(1-c_*)\) and monotonicity of the displayed cubic divided by \(1+\rho^2-.18\rho\) above \(B(1+\omega)\). In particular
\[
 K_1=(1+\rho^2-.18\rho)/(1-c_*)\ge\|\Sigma^{-1}\|,\qquad
 w\ge\frac{\max\{gB+c_* /(gB),\,\rho+c_* /\rho\}}{1-c_*}
 \ \Longrightarrow\ W\preceq wI.
\]
The latter is S11 (4) using \(c/b\le c_*/B\) at the left endpoint. In row A use just \(K_1=2.273,\rho=1.13,w=1.40\).

R255 with \(\beta=K/.479,\ R_*=\max(3,\sqrt{\beta w/B})\) gives \(2b\operatorname{Sym}G\succeq-\zeta I\) for
\[
 \zeta\ge\max\{.01435\beta w^2,\ B^2[2-2/\beta+(1+R_*)(R_*-3)^2/(4\beta)]\},
\]
as in S16 §1. For \(E|G\nu|^2/(\gamma D)\le bu/B\) use
\[
 u\ge Bw\quad\text{initially},\qquad
 u\ge B\min\{w,w+gB-(wg/\gamma_0)(1-e/[g^2(1-c_*)])\}\quad\text{later}.
\]
Indeed in S13 (1) the sharper inverse loss bound is \(e'\le y^2 c/[g^2(1-c)]\), using the actual a in front of the trace, so S13 (2) applies with our e.

## 3. Charge the gap to the same odd shell

Put \(z=\lambda/\gamma,\ v=E(p-1)^2,\ X=y(\Xi+\Lambda-v)/D\). S13 (3), T262 (the signed cross before using the radial upper bound), T223 and T246 give
\[
 t\ge(1-u-\zeta+\zeta z)\gamma,\quad X\ge t-C\sqrt{\lambda t},\qquad
 X^2\le 2z(1-z)\gamma,\qquad 2s=.5(1-v/D)+\gamma-2X.
\]
Here \(\gamma>0\) by T262 and \(t>0\). Take \(C=.1771\) in A–C, .173 in D–E: the row C output implies \(D<.60\) and \(m^2\ge1-B^2[1+(2-1/2.847)\lambda_0D_0+t_0D_0/.951]>.938^2\) by S22 §1. With \(\xi=.80,\ A=(1-C\xi/2)(1-u-\zeta),\ H=(1-C\xi/2)(1-u)-C/(2\xi)\), Young gives \(X\ge[A+(H-A)z]\gamma,\ A>H>0\). Consequently by differentiation take
\[
 \begin{gathered}
 z_1=4A/(3A+\sqrt{9A^2+8A(H-A)}),\quad
 z_2=2A/(2A+H+\sqrt{(2A+H)^2+4A(H-A)}),\\
 f(z)=2z(1-z)/[A+(H-A)z]^2,\quad
 \gamma_+>1/(2AH),\quad\lambda_+>z_1f(z_1),\qquad
 h_+>(1-z_2)f(z_2),\\
 t_+>\sqrt{\gamma_+/2}(1+C\sqrt{t_+}+C^2t_+/8).
 \end{gathered}
\]
These bound \(\gamma,\lambda,\gamma-\lambda,t\), respectively; for t use T262 and the decreasing ratio.

Now (306.1) of G306 uses this very same s. Put
\[
 \begin{aligned}
 c_1&=B^2 D_0h_+/.30,\quad
 q=B\sqrt{\lambda_+/2}\left[1+\tfrac12K_1^2K^{5/2}\rho\sqrt{c_1}\right],\\
 c_2&=(1-B^2\lambda_+/2)/8
       -(K_1/16)\left[2\sqrt{K B^2\lambda_+/2}+\sqrt{B\gamma_+K\rho}\right]^2.
 \end{aligned}
\]
We have \(c\le c_1\) by §1, \(v\le\Lambda/2\), and \(u_b-z_c/2\le(1-g)b^2\kappa\) by G302. Therefore
\[
 2s/\sigma\ge .963\kappa-q\sqrt{\kappa}+c_2-\gamma/2,
\]
since \((1-B^2/4)^2-(1-g)B^2/2>.963\). By (1) without its last fraction and \(k\le\gamma/.30\), \(\gamma\ge g/[1+(2-g)B^2/.30]>.38\), so \(c_2-\gamma/2<0\). Multiply by \(\sigma/.30\), and use \(2s\le.5+(1-2H)\gamma-.6(A-H)k\). This yields
\[
 .30[.963+2(A-H)]k\le .5+(1.15-2H)\gamma+.30(q\sqrt k-c_2).       \tag{2}
\]
In (2) replace \(\gamma\) by \(\gamma_+\) if \(1.15-2H\ge0\), and by \(g-(2-g)B^2k\) otherwise. The positive root in \(\sqrt k\) bounds k after squaring.

## 4. Exterior displacement and size

For \(w_s=\min(1.58,B+\sqrt{t_+D_0/.469})\) one has \(Z\preceq w_s M\) by S22 and the \(\Theta\) estimate. Take
\[
 P_1=(1-u-\zeta)/(1+1.15 w_s),\qquad
 P_2=\frac{(1-u-\zeta/2)^2}
 {1+1.15u/B+\max(0,1.15B h_+D_0/.479-u)} .
\]
Both give \(W_{\rm ext}(1.15)/b\ge P_i\gamma D\) by S16 §1. In the second denominator use \(\|G\|^2\le\gamma D/.479\) with \(\operatorname{tr}{\cal R}=(\gamma-\lambda)b^2D\) before dividing by \(\gamma bD\); this explains the improvement from \(\gamma_0\) to \(h_+\). With \(z_0=0\) in A,B and .08 in C–E, we have \(z\ge z_0\) since \(2z\ge H^2[g-(2-g)B^2 k_+]\). As in S16, T134 (134.1) with T135 §1 gives \(1-y>\ell\gamma D\) for
\[
 \ell\le[\max(P_1,P_2)+Bz_0/.586]/(1+B/.586).
\]
Finally put \(e_+=B^2 k_+,\ r_+=\gamma_+-g+(2-g)e_+\). With (1), use
\[
 D\le(1-g)r_+/[(g-e_+)^2+(g+\ell\gamma_+)r_+]
\]
in B–E since \((g-e_+)^2>\ell r_+^2\); in A take the unrestricted maximum \((1-g)/[g+\ell(g-(2-g)e_+)+2(g-e_+)\sqrt\ell]\).

These are five successive substitutions on the same core, not a partition of pressure, moments or ranks. Initially \(D_0=1\); then take the previous row's upper bounds and lower price.
\[
 \begin{array}{c|rrrrrrr}
 &g&\omega&\rho&w&\zeta&u&\ell\\\hline
 A&.480&-&1.13&1.40&.063&.308&.162\\
 B&.486&.93&.895&1.063&.052&.226&.206\\
 C&.488&.66&.708&.805&.052&.155&.289\\
 D&.490&.51&.608&.683&.052&.123&.340\\
 E&.490&.44&.562&.627&.052&.108&.367
 \end{array}
\qquad
 \begin{array}{c|rrrrrr}
 &\gamma_+& t_+&\lambda_+& h_+& k_+&D_+\\\hline
 A&1.61&1.065&.982&.923&2.49&.637\\
 B&1.23&.921&.750&.703&1.63&.552\\
 C&1.01&.828&.614&.579&1.38&.481\\
 D&.92&.785&.560&.531&1.26&.442\\
 E&.89&.771&.539&.511&1.22&.427
 \end{array}
\]
For verification the \(\omega\) roots in B–E are below \(.92089,.65907,.50134,.43303\); available \(\ell\)'s exceed \(.16233,.20672,.28919,.340006,.36784\). The squared positive roots in (2) are below \(2.48912,1.62373,1.37067,1.25900,1.21092\); the D quotients are below \(.63612,.55190,.48090,.44144,.42632\). Only rational operations and positive square roots are needed.

Since \(1.22(.30/.23)<1.592\), T263 row 1 now applies. Then
\(d<(1.427-.675(.18)^2)/(.675\cdot.18)^2<95.19\), so \(k=\kappa\).
