# S-OPTION-07. An inverse-metric tangent for the weighted pressure square

Conditional scalar contraction toward the T247/G297 aperture, under ordinary even stability. This does **not** assume a post-position gap. In particular under the V96 compression at \(b\le.065\), with \(a/b\le1\), one has
\[
 D\le.50,\quad \Gamma\le .635\,\epsilon,\quad c_0\le5.9\,\epsilon
 \quad\Longrightarrow\quad D<.225,\qquad \epsilon=b^2D,            \tag{1}
\]
where notation is T245/G297. The proof gives several other rows below. They are separate implications with their indicated inputs, not unconditional bounds.

## 1. The tangent

Use \(F=EY\nu^\top,\ \Sigma=EYY^\top,\ N=E\nu\nu^\top,\ C=N-F\Sigma^{-1}F,\ c_0=\operatorname{tr}C,\ M=EA,\ Z=EA^2,\ \mathcal R=Z-N+bNF^{-1}N\), \(s=|A|\), \(Q=Es^2,\ p=1+P=au,\ v=EP^2,\ B=ab,\ y=a/b,\ \Lambda=1-B-Q,\ \Gamma=\Lambda+\operatorname{tr}\mathcal R\). Suppose a smooth compact convex centrally symmetric stationary core is ordinarily even volume stable, with
\[
 0<b\le b_0=.065,\qquad 0<y\le1,\qquad
 Z\preceq .385M,\quad Z\preceq .070I_n,
\]
the last two supplied by V96 in its domain. Fix constants
\[
 .072\le d_-\le D=d a^2+B-1\le d_+\le.50,\qquad
 \Gamma\le \gamma\epsilon,\quad\gamma\le.65,\qquad
 c_0\le j\epsilon,\quad e=j b_0^2 .
\]
The notation \(d_-,d_+\) is for bounds on the dimensionless D, not dimension. Set \(K=1.078,\ g=.498,\ r=gb\).

The geometric bounds used are as follows. Since \(N-bNF^{-1}N\preceq Z\preceq .385(F-bN)\), diagonalizing \(F^{-1/2}NF^{-1/2}\) gives \(N\preceq .385 F\) (the factor \(1-bt\) is positive since \(M\succ0\)). Hence \(N\preceq .070I_n/(1-.385 b)\prec .072 I_n,\ \|\Sigma^{-1}\|\le K,\ \|\Sigma\|\le(1-b^2/4)^{-1}<1.002\), using the T245 Gram estimate. Norms with double bars are operator, single bars Hilbert–Schmidt. With
\[
 U=\Sigma^{-1/2}F\Sigma^{-1/2},\qquad I(h)=\operatorname{tr}\Sigma h(U),\qquad
 C'=\Sigma^{-1/2}C\Sigma^{-1/2},
\]
R27 gives \(U\succeq r I_n\), since \(3-Q\le2+1.325 b^2\) and
\((1-b_0^2/4)/(2+1.325 b_0^2)>.498\).
Recall
\[
 I(1)=(1+D)/a^2,\quad I(t)=1/a,\quad I(t^2)=1-c_0,\quad I((t-a)^2)=D-c_0 .
\]
Thus \(y\ge g(1+D)\). In the U eigenbasis \((C'\Sigma)_{ii}\) are nonnegative weights summing to \(c_0\): use \(\Sigma^{-1}=I_n-bU+U^2+C'\), as in (245.8).

Choose \(u_0\ge .01\) and the **bounded** shifted test
\[
 H=\Sigma^{1/2}h(U)\Sigma^{-1/2},\qquad
 h(t)=\frac r t(t-a)+\left(1-\frac r t\right)u_0 b .
\]
This is a two-point interpolation: it agrees with \(t-a\) at the lower edge and at a second contact \(a+u_0b\), yet it stays of order b even when t does not. In particular
\[
 t(t-a-h(t))^2\le (t-r)(t-a-u_0b)^2.                               \tag{2}
\]
Let \(J=F\Sigma^{-1}-aI_n\). Because \(N-aF=JF+C\), the dual quadratic is
\[
 2H:(N-aF)-\operatorname{tr} HFH^\top
 =I(t(t-a)^2)-I(t(t-a-h)^2)+2H:C .
\]
Here \(H:C=\operatorname{tr}(C'\Sigma h(U))\ge(r-a)c_0\). Integrating (2) and using
\(I((t-r)(t-a))=rD/a-c_0\) gives
\[
 \frac{2H:(N-aF)-\operatorname{tr}HFH^\top}{bD}
 \ge g-(2-g)e+2u_0(g-e)-u_0^2 W_0,\qquad
 W_0=\frac{1-g(1+d_-)}{d_-}.                                      \tag{3}
\]
Indeed \(b I(t-r)/D=(y-g(1+D))/(y^2 D)\le W_0\), since \(2g(1+D)>1\).

## 2. Uniform cost of the test

Define
\[
 k=b_0\sqrt{1.002K}(g+u_0),\quad
 h_*^2=K(1+u_0^2 W_0/g),\quad
 z_*^2=b_0^2\left(g+u_0\sqrt{(1-g)^2/d_-+g^2}\right)^2+k^2e .
\]
Then \(\|H\|\le k,\ |H|\le h_*\sqrt D,\ E|H\nu|^2\le z_*^2D\).
Indeed \(r-a\le h(t)\le r+u_0b\). Convexity gives
\(r I(h^2)\le I(t h^2)\le r I((t-a)^2)+u_0^2 b^2 I(t-r)\).
Also \(E|H\nu|^2\le I(t^2 h^2)+k^2 c_0\). Apply the triangle inequality to
\(th=r(t-a)+u_0 b(t-r)\), using \(I((t-r)^2)\le(1-g)^2+g^2 D\)
by \(g(1+D)\le y\le1\).

Set
\[
 V=e+(.385+b_0)b_0[\gamma+2(1-g)e]+2b_0(.735)e .
\]
Then \(\operatorname{Var}(A-a\Pi)\le VD\) in squared Hilbert–Schmidt units. In fact \(E(A-a\Pi)=J(I_n-N)-bC,\ \operatorname{tr}J\Sigma J^\top=D-c_0\), so
\[
 \operatorname{Var}(A-a\Pi)
 \le c_0+\operatorname{tr}J(N+bF)J^\top+2b\|J\|c_0 .
\]
Use \(\|J\|\le\sqrt{K D}<.735\), \(N\preceq .385F\), and
\(\operatorname{tr} JFJ^\top\le \Gamma/b+2(a-r)c_0\) by expanding the exact square of \(N-aF=JF+C\) as in (245.8) and retaining \(J:C\ge (r-a)c_0\).

Apply the weighted square of G297 §1 at H instead of its unconstrained optimal regression. Using \(Z-aM=J F+C-b(NF^{-1}-aI_n)N+\mathcal R\), or equivalently \(Z-aM=(NF^{-1}-aI_n)M+\mathcal R\), one must keep track of the distinction between M and F here. Put \(G=NF^{-1}-aI_n\). Then
\[
 \begin{split}
 a\Xi=E p\Theta\ge{}&
   2H:(N-aF)-\operatorname{tr}HFH^\top+2H:\mathcal R\\
 &-b\,\operatorname{tr}GNG^\top+b\,\operatorname{tr}(H-G)N(H-G)^\top\\
 &+E P(H^\top H:A)-v\|H\|^2/a .
 \end{split}                                                      \tag{4}
\]
This is the exact completion using \(p^{-1}=1-P+P^2/p\) and \(\operatorname{tr}(A/p)\le 1/a\).

Use \(2v\le\Lambda\le\Gamma\) and the harmonic upper bound \(y\Xi/D\le\sqrt{\gamma/2}\) of T223.2. In (4) we have
\[
 |E P(H^\top H:A)|\le\sqrt v\, k(h_* D\sqrt V+a z_*\sqrt D),
 \qquad E|G\nu|^2\le .385\,\Gamma/b\le .385 b_0\gamma D.
\]
The first uses the centered fluctuation of \(A-a\Pi\) and \(E|H\nu|^4\le k^2 E|H\nu|^2\). Set \(z_0=\sqrt{.385b_0\gamma}\). If \(z_*\le z_0\), the second line of (4) has loss at most \(b D(2z_0 z_*-z_*^2)\) by Cauchy and monotonicity. Finally \(2H:\mathcal R\ge-2k\Gamma\). Consequently the **right side of (3)** cannot exceed
\[
 \sqrt{\gamma/2}+2z_0z_*-z_*^2+2b_0 k\gamma
  +k\sqrt{\gamma/2}\left(h_*\sqrt{Vd_+}+b_0 z_*\right)
  +\frac{\gamma k^2}{2g(1+d_-)}.                                 \tag{5}
\]

## 3. Some contractions

Each row is independent. All comparisons are direct substitutions in (3),(5), or squaring of positive numbers. Each has \(z_*<.056<.115\le z_0\). The first four inputs are bounds as in §1. The contradiction shows \(D<d_-\) assuming the displayed \(d_+,\gamma,j\) and the common hypotheses.
\[
\begin{array}{llll|r|rr}
 d_-&d_+&\gamma&j&u_0& (3)\text{ RHS above}& (5)\text{ below}\\\hline
 .245&.50&.650&6.60&.30&.59859&.59304\\
 .225&.50&.635&5.90&.27&.58967&.58508\\
 .190&.36&.635&3.00&.21&.58824&.58213\\
 .150&.245&.600&2.60&.17&.56475&.56421\\
 .110&.15&.550&2.00&.12&.54425&.53834\\
 .080&.15&.530&1.65&.08&.52912&.52748
\end{array}
\]
No input to a later row is implicit in an earlier one. This is an auxiliary contraction, not a finite-pressure exclusion by itself.
