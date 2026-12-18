# R247. Simultaneous shell contraction for small pressure

Assume T245 notation with ordinary even stability in T133's hypothetical positive maximizing contact, \(0<b\le b_*=.065,\ y=a/b\in[1/2,1]\), \(D>0\). Use V96, T248, G298, the **identities and proof** of R246-affine-center and G297 (not their aperture-dependent conclusions), and ordinary T223 as justified by T244. There is no hypothesis on effective dimension. Put
\[
 \epsilon=b^2D,\quad \lambda=\Lambda/\epsilon,\quad
 \gamma=\Gamma/\epsilon,\quad t=T/D,\quad C_0=N-F\Sigma^{-1}F,\quad c=\operatorname{tr} C_0.
\]
Then
\[
     D<.065,\qquad \gamma<.520,\qquad \lambda<.27,\qquad c<1.5\epsilon .       \tag{247.1}
\]
This is entry to T249, then T247a and G297a. There is no need to assume \(y\ge.94\) at entry. The estimates below are successive contractions on one and the same shell, not a subdivision of contact parameters.

## 1. First estimates and a one-dimensional lower bound

By V96 and T245, \(1-Q\le(y+.714)b^2,\ m=Es>.992\) (use \(E(s-1)^2\le1.61b^2\)), \(Z\preceq.385 M,\ \|Z\|\le.070,\ F\succeq b I/(3-Q)\succ.494 b I\). Here and below \(\|\cdot\|\) denotes operator norm. The R27 trace bound gives
\[
 D\le(3-Q)y-1+B-3a^2\le2y-1+(1.714 y-2y^2)b^2<1
\]
by monotonicity in y. Since \(M=F-bN\succ0,\ Z\succeq N-bNF^{-1}N\), conjugating by \(F^{-1/2}\) and dividing on each eigenvalue of \(F^{-1/2}NF^{-1/2}\) gives \(N\preceq.385F\), hence \(\|N\|\le.070/(1-.385b)<.072\). Thus
\[
 .928 I\preceq\Sigma\preceq(1-b^2/4)^{-1}I\prec1.002 I,\quad
 \|\Sigma^{-1}\|<K_0=1.078.
\]
By T248, \(t<.741,\ \lambda\le1.03t<.77\). For positive contractions X,Y, \(XY+YX\succeq(X+Y)^2-X-Y\succeq-I/4\). Therefore for \(G=NF^{-1}-a I\), \(b\operatorname{Sym}G\succeq-(.072/(8\cdot.494)+b^2)I\). The exact square before T245 (245.3) gives
\[
 t\ge[1-.385b-.072/(4\cdot.494)-2b^2]\gamma>.93\gamma,\qquad \gamma<.80 . \tag{247.2}
\]
If \(\gamma=0\) the strict inequality follows from positive T.

With \(U=\Sigma^{-1/2}F\Sigma^{-1/2}\), V232 gives
\((3-Q+b^2)U\succeq b(I+3U^2)\). Take \(g=.498\) initially and \(g=.499\) once \(D\le.50\). Then \(U\succeq gbI\): test the spectral inequality at \(gb\), using \(3-Q+b^2\le2+(2+.77D)b^2\). Set \(I(f)=\operatorname{tr}\Sigma f(U),\ e=c/D\),
\(\delta=I((u-gb)(u-a)^2)/(bD)\) with u a scalar variable. **This g and \(\delta\) are local to R247; take \(g=.4994\) anew in T247a.** V232 §1, retaining its weighted Cauchy, yields
\[
 \gamma\ge g-(2-g)e+\delta,\qquad
 \delta\ge\frac{(g-e)^2 D}{1-g(1+D)}\qquad(e<g).                 \tag{247.3}
\]
Indeed the sharper fraction uses \((g-ye)^2D/[y-g(1+D)]\), whose denominator is positive since \(g-ye>0\). No numerical-range bound on \(F\Sigma^{-1}\) is used here.

## 2. The centered normal fit

For each set of upper bounds on \(D,t,\lambda\), write \(h=\lambda+\sqrt{\lambda t/.995},\ S=\lambda+t/.995,\ j=E(\theta-a)^2/\epsilon,\ Y=\operatorname{Var}(A+\theta\nu\nu^\top)/\epsilon\). The argument of R246 §§1–2 gives
\[
\begin{split}
 R_j&=t+b_*^2\lambda+b_*\sqrt{h(2.5j+h)},\\
 \sqrt j&\le\sqrt{(4t/3+b_* h)/1.91875}+b_*\sqrt S/.992+\sqrt D R_j/.992^3,\\
 1.995Y&\le 2.611t+b_*(1.565j+h)+b_*^2R_j/.992^2
      +2\lambda+4b_*\sqrt{\lambda j/2}
      +4\sqrt{(1+b_*^2j)D Y\lambda/2}.
\end{split}                                                         \tag{247.4}
\]
Here \(S,h\) bound respectively \(\operatorname{Var}s/\epsilon,\operatorname{Cov}(q,s)/\epsilon\); the support variance is at most \(\lambda\epsilon/2\), and \(EK\le t\epsilon\) by T248. No conclusion from the last, conditional step of R246 is needed.

In (246.2), \(b\|F^{-1}+b(I-N)^{-1}\|<2.03\) and \(0\preceq C_0\preceq N\); hence \(\epsilon Y\ge\mathcal E\ge c[1-2.03\min(.072,c)]\), so
\[
          c/\epsilon\le Y/(1-2.03\, b_*^2D Y/.85).                \tag{247.5}
\]
The denominator is positive at each use below. For clarity here are the substitutions into (247.4–5). At each j or Y entry the right side of the respective inequality is strictly smaller than the left, and their ratio decreases with that variable. All entries in the last three columns are upper bounds, using the preceding entries of the same row.
\[
\begin{array}{c|ccc|ccc}
 & D & t &\lambda &j&Y&c/\epsilon\\\hline
 A&1&.75&.77&3.60&4.97&5.9\\
 B&.50&.594&.612&1.75&3.03&3.2\\
 C&.30&.594&.612&1.41&2.62&2.8\\
 D'&.30&.594&.34&1.31&1.94&2\\
 E&.18&.594&.30&1.09&1.66&1.7\\
 F&.10&.594&.27&.92&1.47&1.5
\end{array}
\]

Apply A. At \(D=.50,\ e\le5.9 b_*^2\), (247.3) gives \(\gamma>.902\), impossible. Hence \(D<.50\). Now G298 applies (T248 supplies the center and ratio hypotheses). It gives
\[
 t\le\sqrt{\gamma/2}\,(1+.058\sqrt t+.000421 t).
\]
By (247.2), \(t<(1+.058\sqrt{.741}+.000421(.741))^2/1.86<.594\), and \(\gamma<(1+.058\sqrt{.741}+.000421(.741))^2/(2\cdot.93^2)<.638\). Also \(\lambda<.612\). Apply B. At \(D=.30,\ e\le3.2 b_*^2\), (247.3) would give \(\gamma>.679\), so C applies.

## 3. A common lower bound on the weighted square

Put \(B_m=F\Sigma^{-1}-aI\). In G297 use \(\rho=\|U\|\) and the following upper bounds, written as functions of the input upper bounds \(D,\lambda,\gamma,c/\epsilon\) and \(e=b_*^2(c/\epsilon)\) for the rest of this paragraph. Take \(g=.499\), and
\[
\begin{split}
 d_0&=\gamma-g+(2-g)e,\quad P_0=(d_0 b_* D K_0)^{1/3},\quad \rho_0=b_*+P_0,\\
 B_0&=1.040\max((1-g)b_*,P_0),\qquad G_0=B_0+eD/(.494 b_*),\\
 H_0&=(1-g)b_*+.08 B_0+eD/(8\cdot.494 b_*).
\end{split}
\]
Then \(\delta\le d_0,\ \rho\le\rho_0,\ \|B_m\|\le B_0,\ \|G\|\le G_0,\ \operatorname{Sym}G\succeq-H_0 I\). Indeed \((\rho-a)_+^3\le\delta bD K_0\) by the largest U eigenvalue; \(B_m\) is similar to \(U-aI\) via \(\Sigma^{1/2}\) with condition number below 1.040. Moreover
\[
 \|B_m-(U-aI)\|\le
 (\|\Sigma^{1/2}-I\|\sqrt{1.078}+\|\Sigma^{-1/2}-I\|) B_0
 <.08 B_0 .
\]
Apply the contraction anticommutator to \(C_0F^{-1}\) in \(G=B_m+C_0F^{-1}\); here \(c/b\le eD/b_*\) since the original bound is on \(c/(b^2D)\).

As in G297 §§2–3 write
\[
\begin{split}
 i&=g^2 b_*^2+(\rho_0+g b_*)b_* d_0,\\
 \mathcal N&=i+e(G_0^2+2\rho_0 B_0+K_0 eD),\\
 V_0&=e+b_*^2(g+d_0)+i+e(B_0^2+2b_* B_0),\\
 E_0&=\mathcal N+2b_*H_0\gamma+\lambda G_0^2
          +G_0\sqrt{\lambda/2}
          \left[\sqrt{(\gamma/.494)D V_0}+b_*\sqrt{\mathcal N}\right].
\end{split}
\]
Then \(\mathcal N,V_0\) bound \(E|G\nu|^2/D,\operatorname{Var}(A-a\Pi)/D\), respectively. By (297.2), using the lower bound on \(\operatorname{Sym}G\) against \(\mathcal R\), \(v/\epsilon\le\lambda/2,\ y\ge1/2\), the actual variables satisfy
\[
 y\Xi/D\ge\gamma-E_0,\qquad
 \gamma\le\tfrac12+2 E_0,\qquad \lambda\le 1.003/4+E_0.       \tag{247.6}
\]
Indeed the second estimate is the nonnegativity of T246's \(\Delta\), dropping favorable terms. The first fraction in (223.1), with \(k\le\sqrt{2Sv}\) in that note's notation, gives
\((y\Xi/D)^2\le(\gamma-\lambda)(1+b^2\sqrt{\lambda}/2)\le1.003(\gamma-\lambda)\).
Thus \(\lambda\le y\Xi/D+E_0-(y\Xi/D)^2/1.003\), proving the last assertion.

Here are the successive bounds; the row label imports precisely \(D,\lambda,c/\epsilon\) in §2, and the second column gives the incoming \(\gamma\).
\[
\begin{array}{c|c|ccc|ccc}
 &\gamma&B_0<&G_0<&H_0<&\mathcal N<&V_0<& E_0<\\\hline
 C&.638&.1548&.2653&.0588&.00523&.01869&.067\\
 D'&.638&.1531&.2321&.0547&.00450&.01504&.036\\
 E&.580&.1092&.1495&.0464&.00270&.01213&.0164\\
 F&.535&.0711&.0908&.0408&.00172&.01028&.0081
\end{array}
\]
Each column can be evaluated directly from the formulas without intermediate rounding. Thus C gives \(\lambda<.34\); D' gives \(\lambda<.30,\gamma<.580\); E gives \(\lambda<.27,\gamma<.535\); F gives \(\gamma<.520\). To see the D implications, insert the just-established \(c/\epsilon\) bound in (247.3). At the next D threshold after D', E and F, respectively \(.18,.10,.065\), its right side exceeds \(.591,.541,.523\), respectively. Monotonicity excludes all larger D in each case and verifies the next input. This proves (247.1).
