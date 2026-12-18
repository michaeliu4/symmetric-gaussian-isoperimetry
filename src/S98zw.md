# S98zw. Second effective rank: the radial covariance price and the odd spectral gap

**Scope.** At a positive maximizing T133 paired-hazard contact assume \(n=k+2,\ .15\le b\le.17\), where n is the essential rank of the actual dimension-free winner, so both even stability and the free-line odd tests are legitimate. This note supplies the necessary estimates
\[
 S<1.21,\quad l<.85,\quad lS<.822,\qquad
 E(F-\ell/4)^2<.222S,\qquad E(F-B\ell/4)^2<.235S,\qquad
 u>1.55,\quad \lambda_{n+1}(-\mathscr D\mid {\rm odd})>1.38.
\]
In particular the spectral method survives a second excess dimension. This is not yet a contact exclusion. We use notation from S98zh, S98zt and the angular calculation of S98zu, but not their bottom-rank hypotheses or numerical conclusions as black boxes.

## 1. Spectral shape prices

Write \(d=n-1=k+1,\ U=Eu,\ a=1/U,\ \epsilon=a^2,\ B=b/a,\ S=E|x-U\nu|^2=d+B-U^2,\ p=au,\ F=(u-U)/a,\ \ell=|x|^2-d-B,\ q=|A|^2,\ Q=Eq,\ l=(1-Q-ab)/(\epsilon^2 S),\ v=EF^2/S\). E denotes normalized Gaussian boundary expectation. Here T133 and S98s yield
\[
 1<b\sqrt k\le1+.413/k,\quad k\ge35,\quad \sqrt k<R<U,\quad
 0<S<n-r<2,\quad 1<B<1.045,\quad \epsilon<1/35,\quad R/U>.972,
\]
where \(R\) denotes the comparison radius and \(r=1+R(R-b)\). Use \(B^2\le(1+.413/k)^2(1+(1+B)/k)\) and \(R/U>\sqrt{k/(k+1+B)}\). Keep (zh.1), in particular \(2v\le l\), and \(N=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ C=M+aN,\ T=M+bN,\ \Sigma=I-N+bT\preceq1.008I,\ D_e=E(A+a\nu\nu^\top-C)^2\).

Since \(E|A-a\Pi|^2=\epsilon S(1-\epsilon l)\), initially \(3-Q\le2+3.045\epsilon\), so R27 gives
\[
 C/b\succeq I/(3-Q)+[2/(3-Q)-1+1/B]N\succeq .479I+.91N.
\]
Thus (zt.1) gives \(N\preceq4.23\epsilon C/a\) by \((2+1/.479)/(1-1.09/35)<4.23\). Also
\[
 Z+\epsilon N=C^2+D_e\preceq 2a C+\epsilon(S-1)I\preceq4.09a C .
\]
Consequently \(M-bZ\succeq.75 C\). To use the trace calculation of S98zh §1, replace the upper bound on each coefficient there by 2.83: at any eigenvalue \(t\in[.479,1+\sqrt2]\) of \(C/a\),
\[
 2(t-1)+\operatorname{tr}(D_e)/(\epsilon t)\le t+1/t\le2.83.
\]
Hence \(l\le2.83B/[.75(1-.17^4)]<3.95\) by T134 (134.2). This gives \(3-Q=2+\epsilon(B+\epsilon S l)<2+1.274\epsilon\). R27 again gives \(C/b\succeq .49I+.93N\), so \(N\succeq T^\top\Sigma^{-1}T\succeq.49^2\epsilon I/1.008\). Reinsertion yields \(C/b\succeq.497I\), by \(.5-\epsilon(1.274/4-.93\cdot.49^2/1.008)>.497\).

Use the Cayley variance calculation (zh.3)–(zh.4) with \(d\epsilon=1+\epsilon(S-B)\le1+1/35\). In that argument \(H_-\le\sqrt{lS/8}+l/4\le.25+.50l,\ J_0=(B+d\epsilon l)\epsilon S\). For \(Y=2a(A+a\nu\nu^\top-aI)(A+a\nu\nu^\top+aI)^{-1}\) this gives
\[
 E|Y-EY|^2/(\epsilon^2 S)
 \le\frac{2B+(6+2/35)l+8\epsilon H_-}{2-5.045\epsilon}
 <1.19+3.39l.
\]
The paired-increment coefficient of S98zt §2 is at most \(4.17^5/3125<.41\). Thus writing \(W=W(1)\) in T134 gives
\[
 W/(a^3 S)\ge .458(1-\epsilon l)-.41\epsilon(1.19+3.39l).
\]
Here \(.497/(1+.17\cdot.497)>.458\). Apply R159 §1, \( .657<\omega<.76\):
\[
 (n-r-S)/S>1.88\,\frac{a l+\omega W/(a^3 S)}{b+\omega}
 > 2.02 a l+1.49 W/(a^3 S),                                         \tag{zw.1}
\]
since \((R/U)(1+R/U-ab)>1.88\). The l coefficient remains positive after substitution. Thus \(S<.605(n-r)<1.21\).

## 2. Bootstrap and radial covariance

Now \(N\preceq4.44\epsilon I\) by \((\sqrt{1.008}+\sqrt{1.21})^2<4.44\) using the displacement. Reuse (zt.1): \(N\preceq2.51\epsilon C/a\), since \((2+.21/.497)/(1-1.09/35)<2.51\). It follows that \(M\succeq.461aI\) and \(Z\preceq2.54a M\), using the first matrix inequality for \(Z+\epsilon N\) above and \(1+(1+.21/.497)/(1-2.51/35)<2.54\). The ratio comparison of (134.2) gives
\[
 W/(a^3 S)\ge l(1-.17^4)(1-2.54\cdot.17^2)/[1.045(1+2.54\cdot.17)]\ge.617l .
\]
By (zw.1), \(S(1+1.26l)<n-r\) since \(1.88[.617+(1/1.045-.617).15/.91]>1.26\).

Let \(z=E u\,\operatorname{tr} A(A-a\Pi)^2/(\epsilon S)\). The supporting Gram estimate of (zl.2), bounding \(\sqrt S+\sqrt{4.44}a<1.46\) and \(\sqrt l\le(1+l)/2\), yields
\[
 l\le\beta(l)z,\qquad
 \beta(l)=\frac{1.045\{1+[1.46\sqrt{1.21/2}(1+l)/2+.605l]/(.461\cdot35)\}}
 {(1-.17^4)(1-2.54\cdot.17^2)} .
\]
On the other side apply the proof of (zh.8)–(zh.9), with Brendle defect at most .367 as in S98zt and \(2e^{.367/6}<2.13\). Use \(S<1.21,\ .0316S<.0383,\ .0967\sqrt S<.107,\ -(2+B-3S)/4\le.16\). Then
\[
 z\le z_*(l)=.523+[\,.16l+2.13^3\cdot1.10(\sqrt{l/2+.0383}+.107)^3\,]/35 .
\]
The product \(\beta(l) z_*(l)\) is increasing convex (each positive factor is). At \(.85,3.95\) it is below \(.837,2.419\) respectively, so this whole interval is impossible. Hence \(l<.85,\ \beta<1.24,\ lS<2\cdot.85/(1+1.26\cdot.85)<.822\).

Instead of separately minimizing the mixed second moment \(\xi=EF\ell/S\), charge its loss **against the actual v**. As in S98zm §1, \(\xi\ge0,\ E\ell^2/S=2-2\epsilon v+B\epsilon\xi\in(1.97,2.02)\) by Cauchy. The same pairing of \(\mathscr D\ell^2\) with F gives
\[
 EF\ell^2/S\ge-8v-1.01S-\epsilon(2S+.045^2)v,\qquad
 \mathcal Q(\ell)/(\epsilon S)\le7.1+16.3v<14 .
\]
Here \(\mathcal Q\) denotes even second variation, and for the last bound use \(2.02(B+2S)<7.1\) and \(v<.425\). Since
\[
 E q\ell/(2\epsilon S)=z+\epsilon[(1+B/2)l-v]\ge l/1.24,
\]
the Cauchy inequality on \(\mathcal Q(F,\ell)/S=E q\ell/(\epsilon S)-2\xi\), using \(\mathcal Q(F)=(l-2v)S\), implies
\[
 \xi\ge l/1.24-\tfrac12\sqrt{14\epsilon(l-2v)}.
\]
Complete squares in \(\sqrt{l-2v}\). For \(1\le c\le B\), as \(\xi\ge0\),
\[
 \begin{split}
 E(F-c\ell/4)^2/S&\le 2.02c^2/16+(1-1/1.24)l/2+14\epsilon/32,\\
 \operatorname{Var}(\mathcal R)/S&\le2.02+(2-4/1.24)l+14\epsilon/2<2.22,
 \qquad \mathcal R=|x-\nu/a|^2=S+\ell-2F.
 \end{split}
\]
This proves the two stated centered bounds, and gives
\[
 \|\mathcal R\|_2<2.04,\quad
 \sqrt{\operatorname{Var}\mathcal R}<1.64,\quad
 \|\ell\|_2<1.565,\quad \|F\|_2<.642,\quad \|F-\ell/4\|_2<.521 .
\]
Finally S98zj §3 with \(h_0=1.55,\ N_{\rm upper}=4.44/35,\ .49/35\) in the two signed terms, \(b\le.17,\ \Sigma\preceq1.008I\), proves the support lower bound \(u>1.55\). Indeed for any direction with \(|x_e|\le1.55\), the fourth moment is \(>1.601\), the Taylor lower bound on \(E e^{x_e^2/2}\) is \(>1.707\) while the drift upper bound is \(<1.530\). Use \(b^2\ge\epsilon\) before taking the upper endpoint of \(\epsilon\) in these expressions.

## 3. Angular transfer

Repeat S98zu. With \(h=|\nabla\log p|^2\), one has \(Eh\le.822\epsilon^2\); \(B\epsilon/p<.11,\ h\le\mathcal R\). The fourth-moment inequality is now \(.985E\ell^4\le(6\cdot2.04+1.045\cdot1.565)\|\ell\|_4^2\), giving \(\|\ell\|_4<3.8\). The entropy estimates on \(\mathcal R+\epsilon S^2/8\) and \(\ell_+\) give
\[
 \|\mathcal R\|_8<7e^{.367\cdot.375}\cdot2.046<16.7,\quad
 \|\ell_+\|_8<7e^{.367\cdot.375}(1.565+1.045\cdot2.046\log(7)/70)<13.5 .
\]
All odd eigenvalues exceed .70 since \(1-\epsilon(1.045+1.21+2\cdot.642\cdot3.61)>.70\).

If the claimed gap fails take \(\lambda=1.38\) in (zu.1), and repeat its signed square completion with \(1.04\) replaced by \(1.05,\ .02\) by \(.025\), as \(B\le1.045\). The bound \(B\epsilon/(2p)\le.065\) remains valid. Thus in (zu.2) take
\[
 \begin{gathered}
 M_4=5.48,\quad M(18,\lambda)\le70,\quad K\ge3+2.85\epsilon,\quad
 N_0\le3(1+2.21\epsilon)+1.065,\quad R_*=1.21+1.64M_4,\quad P_*=1+.642\epsilon M_4.
 \end{gathered}
\]
Here \(M_4\) is an upper bound, not an exact value. With \(C=1.5\lambda-.5,\ Y=C+N_0/2,\ H(t)=16.7^t(.822\epsilon^2)^{1-t}\), the upper bounds are
\[
 \begin{split}
 1.5\operatorname{Err}&\le.375(\lambda-.70)\epsilon^2\cdot3.8^2 M_4<.0165,\\
 [Th]&\le70[(1+1.21\epsilon)H(8/63)+13.5\epsilon H(17/63)]<.454,\\
 \epsilon\Big[-2Y&+(C+N_0)1.21+
 \frac{(Y+.025)^2(1+\epsilon R_*)}{2(1-1.05\epsilon)}
 +1+1.575P_*+2N_0\cdot.521 M_4+\epsilon R_*/2-2.85\Big]<.949 .
 \end{split}
\]
Use \(T=\epsilon|x|^2\) in the second line only. Substitution of the upper endpoints \(\epsilon=1/35,\ N_0=3(1+2.21/35)+1.065\) suffices as in S98zu. The sum plus C is strictly below 3, the desired contradiction.
