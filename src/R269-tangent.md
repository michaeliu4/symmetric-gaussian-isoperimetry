# R269. Project the residual's output before paying its width

Under R267 and
\[
 D\le .0676,\quad r\le .05,\quad\kappa\le .32,\quad
 \gamma\le .547,\quad\lambda\ge .16
\]
we have the conditional estimate
\[
 W=\|\nabla f\|_2/\sqrt D < W_*=.052+.60r+.22D.                       \tag{269.1}
\]
Here and below the letters of R267 are retained. The geometric gain is to extract the entire normal part of the regression error, not just remove the mean. It costs only the variance of the scalar already being estimated.

## 1. Unshifted prices

Put \(B=.22,\ g=.492,\ e=.01549,\ s_*=1.013,\ K=1.022,\ h=(\|U\|-a)_+,\ \rho=B+h\).
Then \(c\le e D,\ y\ge .8947\). Equation (267.2) gives \(h<.066\), whence \(\|\Sigma^{-1}\|\le K\) via \((1+.286(.066))/(1-.0676e)\). Translate the top summand as in (267.2), now at \(\omega=.60h\), to get
\[
 r\ge 2(g-e)(.60)h+
 \left[(h/B+.402)(1-.60B)^2/K-.508(.60)^2\right]h^2/D
 \ge .57h+(.113+3.35h)h^2/D.                                     \tag{269.2}
\]
In particular \(h<.06\), since the right side at .06 exceeds .0509. Thus \(\|N\|<.081,\ \|B_0-U\|\le .10c,\ |B_0-B_0^\top|\le .301c,\ \|L_0-B_0\|\le .24c\), where \(|\cdot|\) is Hilbert–Schmidt and \(\|\cdot\|\) operator norm. These are precisely R267's estimates with \(K^2s_*^2\rho<.301\). As there,
\[
 \operatorname{osc} V\le .112+h+.148D,\qquad
 |G-G^\top|\le(.301+1.351/(\sqrt2 b))c.
\]
For the improved skew note that \(bF^{-1}\) has spectral width at most \(2.055-.20/(1.013\cdot .28)<1.351\). Each rank-one projection has commutator of Hilbert–Schmidt norm at most width divided by \(\sqrt 2\) (twice a scalar variance in the square). Sum over \(C_0\).

## 2. Retain the normal loss

Write \(J_f=\|f\|_2/\sqrt D\). Suppose \(W\ge W_*\). Then
\[
 J_f^2\le (\,.73W+.0061\,)^2+.121^2D =:F(W)^2.
\]
Indeed \(Ef=bD\gamma\), and \(\|f-Ef\|_\infty\le .122\): the upper bound uses \(h+.147D\), the lower one uses \(-.112-(.10e+2.055 B(.32)/8+.121)D\) by the Jordan bound. Centered even stability with \(q\ge 1-ab-D+2P\) gives
\(W^2\ge 1.884X^2-.0211 X\)
for \(X=\sqrt{\operatorname{Var} f/D}\), using \(v=\|P\|_2^2\le .153 b^2D\). The upper root is below \(.73W+.0061\) for \(W\ge .052\) by substitution.

In (267.3) retain
\[
 R^2:=E|A-\Pi L_0\Pi|^2/D
    =E|A-L_0\Pi|^2/D-E|\Pi L_0^\top\nu|^2/D .
\]
The first term is at most \(b^2(\kappa+\gamma-\lambda)\le .707 b^2\).
For the second,
\[
 \begin{split}
 b^2(.238+.984r)
 &\le E|(B_0-aI)\nu|^2/D < .128^2,\\
 R^2&\le .02271-.0476r+.0015\sqrt D+(F(W)+.0202\sqrt D)^2 .
 \end{split}                                                       \tag{269.3}
\]
For the first line expand as \(I[u^2(u-a)^2]/D+\operatorname{tr}((B_0-aI)C_0(B_0-aI)^\top)/D\). Use the tangent and chord of \(u^2\) from \(gb\) and \(I[(u-a)^2]=D-c\); the upper bound is \((gB)^2+B(.28+gB)(.05)+.1121^2e\).
Replacing \(B_0\) by \(L_0^\top\) costs at most \(2(.128)(.541)\sqrt{.081}\,e\sqrt D<.0015\sqrt D\) in the lower bound. To project out the normal, the scalar \(\nu^\top(L_0^\top-aI)\nu\) differs from f in \(L^2\) by at most
\[
 c(.24+\sqrt{K+2.055^2(.32)(.0676)})<.0202D
\]
since \(F^{-1}NF^{-1}=\Sigma^{-1}+F^{-1}C_0F^{-1}\). This proves the second line after using \(b\le B\).

## 3. The scalar opposition

Use \(X_0,Y_0,Z_0\) exactly as in (267.4) with the present \(B,e,K,s_*,\rho\), replacing \(.0005,.211,.216\) respectively by \(.00011,.147,.068\); indeed \(.10c<.00011,\ .10e+2.055 B(.32)<.147\). With \(O=.1123+h,\ L=.112+h\), projecting as in R267 gives
\[
 W\le 2\sqrt{X_0+Y_0 r+Z_0D}
    +.075\rho^2\sqrt D+.00145D+O\,F(W)+(L+.148D)R .                 \tag{269.4}
\]
The skew cost uses \(2\|B_0(V-G)\nu\|_2/\sqrt D\) and
\(1.001\sqrt{s_*+.32(.0676)}(.301B+1.351/\sqrt2)(.32)B<.075\).
The \(L_0-B_0\) cost is at most \(2(.24)e(.193)D\); the .193 bound follows already from R267. At \(f\Pi B_0\nu\), \(2|\Pi B_0\nu|\le O\).

After inserting (269.3), the right side of (269.4) divided by W decreases, so we can set \(W=W_*\) throughout. Now
\[
 F(W_*)\le .73 W_*+.0061+.01465 D/(.0878+.42h),
 \quad R_{\rm upper}(W_*)\le .1571+.018r+.111D+.018\sqrt D\le .171 .
\]
The first uses \(r\ge .57h\) and concavity of the root. For the second, \(W_*<.097,\ F(W_*)<.084\), so the last square in (269.3) is at most
\((.73W_*+.0061)^2+.01465D+.0034\sqrt D+.00041D\); take the chord of the first square between .052 and .097.

Let \(H=.0122+.20h\). In (269.4) use \(2\sqrt u\le H+u/H,\ \sqrt D\le .105+2.381D\). The target minus the resulting upper bound is at least \(C+A r+B_1D\), with
\[
\begin{split}
 C={}&.052-H-X_0/H-L(.1571+.018\cdot .105)
 -.075\rho^2(.105)-O(.73\cdot .052+.0061),\\
 A={}&.60-Y_0/H-.018L-.438O,\\
 B_1={}&.22-Z_0/H-L(.111+.018\cdot2.381)-.148(.171)
 -.075\rho^2(2.381)-.00145-O(.73\cdot .22+.01465/(.0878+.42h)).
\end{split}
\]
Here \(C>.00461-.34h,\ A>.192+.17h,\ B_1>.099\). For the first two and \(Z_0/H<.00318\), multiply by H; the differences are concave by expansion, with positive endpoint values (respectively \(>3.8\cdot10^{-7},1.17\cdot10^{-5},8\cdot10^{-8}\) at either end). After replacing \(Z_0/H\) by .00318 all remaining costs in \(B_1\) increase, giving \(B_1>.0995\) at the right endpoint.

By (269.2) we have
\[
 A r+B_1D\ge h\left[.57(.192+.17h)+2\sqrt{(.192+.17h)(.099)(.113+3.35h)}\right]
 \ge h(.202+1.18h)
\]
by concavity and the two endpoints. Hence the difference is above
\(.00461-.138h+1.18h^2>0\), the desired contradiction.
