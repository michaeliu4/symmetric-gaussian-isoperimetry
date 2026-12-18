# B122. Paying the small exterior-defect region without a test direction

This proves the **integrated angular price** in one subregion of the \(.15\le b\le.20\) maximizing-contact aperture. It does not prove a pressure strip or a full profile. The separate pointwise tube and derivative comparisons must supply the listed angular weights; no such full supply is asserted here. Use R161, V130 and T149 notation. Let \(Y=z\alpha-a\Pi,\ \lambda^2=da^2,\ \chi=\operatorname{clip}(x,I_*)\) for the T149 reference interval \(I_*=[1/\sqrt k,1/\sqrt{k-1}]\), and put
\[
 \mathcal T=\min(.02(s-1)_+^4,.11s),\quad C_x=.135\ (x\le.50),\ .19\ (x>.50),
 \quad \mathscr P_0=(W+.012)G+C_x(x-\chi)^2+\mathcal T .
\]
Take \(W=w\mathcal B_\vartheta\) or greater, with \(\mathcal B_\vartheta\) from T150 and the following first-applicable rows:
\[
\begin{array}{c|cc}
 x\le & w&\vartheta\\\hline
 .24&.60&.65\\ .30&.50&.65\\ .35&.40&.65\\ .38&.30&.70\\ .40&.36&.70\\
 .45&.33&.70\\ .50&.31&.65\\ 1/\sqrt2&.10&.30\\1&0&0
\end{array}
\]
If \(T\ge .193\) and \(L_0=\Lambda/b^2\le.45T\), then
\[
                             .49^2\Lambda\le E\mathscr P_0 .
\]
In particular no directional variance \(E q(L:\alpha)^2\), trace fluctuation or reset cost needs to be established for this part.

## 1. A simpler pointwise pressure than T150 (150.5)

Set \(w_0=2q+7(s-1)^2(s+1)+22G\). We claim \(G/w_0\le\mathscr P_0\). For \(D_0=2q+7(s-1)^2(s+1)\) this is just the optimized scalar inequality
\[
 \sqrt{(W+.012)D_0}+\sqrt{22[C_x(x-\chi)^2+\mathcal T]}\ge1 .
\]
Indeed maximize \(G/(D_0+22G)-(W+.012)G\) over \(G\ge0\), giving \((1-\sqrt{(W+.012)D_0})_+^2/22\). The claimed sign follows using \(k\ge26\) (R139/S98s) and the conservative \(\chi\le.205\). In each angular band use \(\max(0,x_{\rm low}-.205)^2\), including \(x_{\rm low}=.707\) in the final band. Use \(W\)'s rational lower envelope as in T150:
\[
 W\ge\frac{16 w}{(1+q)^2(3+q)}\ (s\le1),\qquad
 W\ge\frac{w[q^2+\vartheta q(q-1)+\vartheta^2(q-1)^2/2]}{s^9}\ (s\ge1).
\]
For \(s\ge1\) check both alternatives for \(\mathcal T\). With \(A=(W+.012)D_0,\ B'=22[C_x(x_{\rm low}-.205)_+^2+\mathcal T]\), check either \(A+B'-1\ge0\) or \(4AB'-(A+B'-1)^2\ge0\). The companion directed replay clears the positive denominator, verifies Bernstein signs on \([0,1],[1,2],[2,4],[4,6]\) (at most four dyadic subdivisions for the first interval only), and ordinary powers of \(s-6\) on \(s\ge6\). There is no parameter subdivision on geometry or rank.

## 2. The actual trace test

Instead of T149's maximizing direction, use P=Y only. Pointwise \(|\Gamma:Y|^2\le \mathscr P_0 w_0 |Y|^2\), because \(|\Gamma|^2=G\). Moreover T149 gives \(E\Gamma:Y\ge b[T-b\sqrt{L_0j}-B L_0]\). If \(l=L_0/T\), R161 (161.1), \(D\le .62k,\ H_*\le L_0+\sqrt{L_0(T-k)/.96}\) imply 
\[
 j/T\le 2.074+.277l
\]
by writing \(k=T-R\) and completing the square in \(\sqrt R\). Thus when \(l\le .45\), \(T-b\sqrt{L_0j}-B L_0>.783T\).

Use \(E q|Y|^2\le Q\lambda^2-(1-ab)^2\le.3568\), \(|Y|^2\le1.33\), \(E(s-1)^2(1+s)<.04\cdot.636\) and \(EG\le.62b^2T\). Then
\[
 E w_0|Y|^2 \le 2(.3568)+7(1.33)(.04)(.636)+22(1.33)(.62)(.04)T
 <.951+.726T .
\]
Cauchy gives \(E\mathscr P_0\ge b^2(.783T)^2/(.951+.726T)\). This is at least \(.49^2(.45)b^2T\) for \(T\ge.193\), by clearing the denominator and checking the first endpoint. For an arbitrary \(l\) the same conclusion holds if
\[
 T[1-.20\sqrt{l(2.074+.277l)}-.04l]^2
 \ge .49^2 l(.951+.726T)
\]
with the bracket nonnegative. This last form can be paired with G171/G172 rather than paying two large covariance errors in the low-directional-norm regime.

**Updated independently checked spatial table.** On .35<x≤.38 one may take .30 times the .70 radial weight. The exact replay uses at most two dyadic subdivisions on each of [0,1] and [1,2] on that band, and no subdivisions on [2,4] or [4,6]. G175's integrated inference is unchanged.