# R151. Quantitative escape of the normal from a fixed plane

Here \(\mathcal P\) is the probability-normalized Gaussian perimeter, not the unweighted area. This argument only needs an origin-symmetric set \(E_0\) of standard Gaussian mass \(1/2\) and finite perimeter in \(\mathbb R^n\), \(n\ge3\). Let \(d\mathbb E=dP_\gamma/\mathcal P\), \(M=\mathbb E\nu\nu^\top\), with decreasing eigenvalues \(m_1\ge m_2\ge\cdots\). M is the normal second moment, denoted N in Stability S95. It is **not** the Schur slack \(S=N-M+bMT^{-1}M\) of R138, where R138's \(N=\mathbb E q\nu\nu^\top\).

For any \(1\le k\le n\), suppose the symmetric Gaussian perimeter profile in V has a tent lower bound \(I_k(v)\ge j(1-2|v-1/2|)\) with \(j>0\). Then
\[
 1-\sum_{i=1}^k m_i\ \ge\
         \frac1{2\pi}\left(\frac1{\mathcal P}-\frac1j\right)_+^2 .       \tag{151.1}
\]
In particular, taking \(k=2\), the inherited centrally symmetric planar profile ([Milman, arXiv:2611.12456v1](https://arxiv.org/abs/2611.12456v1); the Barchiesi–Cagnetti–Julin rearrangement is a structural predecessor) gives \(j=\sqrt{(\log 2)/2}\) since the profile is concave and has this value at half. Consequently
\[
 \mathcal P\le1/\sqrt\pi\quad\Longrightarrow\quad
 \varepsilon:=1-m_1-m_2\ \ge\
 \frac{(\sqrt\pi-\sqrt{2/\log 2})^2}{2\pi}>.00086 .
\]
No first- or second-variation hypotheses on \(E_0\) are used. For the last rounding, \(3.14159<\pi<3.14160\) and \(.693147<\log 2<.693148\) suffice.

**Proof.** Choose V spanned by k leading M-eigenvectors. Put \(f(y)=\gamma_{V^\perp}\{z:y+z\in E_0\}\), an even function with mean \(1/2\). Write \(v_t=\gamma_V(f>t)\). Gaussian BV projection, coarea and the tent imply
\[
 \mathcal P\ \ge\ \int |\Pi_V\nu|\,dP_\gamma
       \ \ge\ \int_0^1 I_k(v_t)dt
       \ \ge\ j\left(1-4\int f(1-f)\,d\gamma_V\right).
\]
Indeed the projected derivative of f is the V-component of the projected Gaussian perimeter vector (by testing Gaussian divergence with fields on V). And
\[
  \int_0^1|v_t-\tfrac12|dt
   \le\int\!\!\int_0^1|\mathbf1_{\{f(y)>t\}}-f(y)|dt\,d\gamma_V(y)
   =2\int f(1-f)\,d\gamma_V.
\]
On the individual fibers, which need not be symmetric, use ordinary Gaussian isoperimetry:
\[
 \int f(1-f)\,d\gamma_V
   \le \sqrt{\pi/8}\int |\Pi_{V^\perp}\nu|\,dP_\gamma
   \le \sqrt{\pi/8}\,\mathcal P\sqrt{1-\sum_{i=1}^k m_i}.
\]
Here the middle perimeter is the integral of fiber perimeters by slicing, and \(\phi(\Phi^{-1}(t))\ge\sqrt{8/\pi}\,t(1-t)\). To see the latter, subtract the right side from \(\phi(x)\) at \(t=\Phi(x)\): the difference is zero at \(x=0,+\infty\), and the sign of its derivative for \(x>0\) is that of \(\sqrt{8/\pi}(2\Phi(x)-1)-x\), strictly concave with initial derivative \(4/\pi-1>0\). Combining the bounds yields (151.1). Alternatively the two inequalities for the squared components can be combined by Minkowski before rearranging; this is not needed for the stated constant.