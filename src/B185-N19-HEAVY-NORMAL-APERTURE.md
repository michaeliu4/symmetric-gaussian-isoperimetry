# B185. A narrow normal aperture for the next effective dimension

**Scope.** Assume a positive T133 contact at the \(16/17\) tie in effective dimension \(n=19\), with inherited T134/B119 exterior comparison, R192/R266 cubic and residual bounds, and R276 normal bound. This is a necessary inequality, **not a contact exclusion**. The nonround-contact assumption is needed for the T133/T134 interfaces. Use the notation of S98zzzc: \(d=18,\ a=1/Eu,\ B=b/a,\ \epsilon=a^2,\ S=E|Y-\nu/a|^2,\ l=\Lambda/(\epsilon^2S)\), and \(bT=E\operatorname{tr} A(A-a\Pi)^2\).

## 1. Curvature and displacement prices

We have \(16<r_*<17,\ R_*>4,\ R_*<1/a\). Since \(d a^2+ba\ge1\), direct substitution at \(b=.25342\) gives \(a>.22876,\ \epsilon>.05233,\ B<1.108\); the radius gives \(\epsilon<.0625\). Initially \(S<3\). From R192 and R266,
\[
 T<.88\epsilon S,\quad l\le .90 B^2 T/(\epsilon S)<.973,\quad
 3-Eq=2+ab+\Lambda <2.076.
\]
Write \(M=E Y\nu^\top/a,\ N=E\nu\nu^\top,\ C=E(A+a\nu\nu^\top)\). R27 and the covariance lower bound \(N\succeq\epsilon M^2/1.017\) give
\[
 M\succeq\frac{B}{2.076}(I+2N),\qquad
 C/b\succeq\left[\frac1{2.076}+
  \left(\frac2{2.076}-1+\frac1{1.108}\right)
  \frac{(.25083/2.076)^2}{1.017}\right]I\succ .494 I .
\]
Use exactly the dimension-aware Cayley proof of S98zzzc §1 with \(d=18\), not the earlier \(d\epsilon\le1\) shortcut. The hinge satisfies \(\sqrt{lS/8}+l/4\le .125+l\) by completing a square. For \(Y_C=2a(\widetilde A-aI)(\widetilde A+aI)^{-1}\) and the same \(W\) as in S98zzzc this gives
\[
 \frac{E|Y_C-EY_C|^2}{\epsilon^2S}
 \le\frac{2B+(36\epsilon+4)l+8\epsilon(.125+l)}
             {2-(B+2S)\epsilon} <1.465+4.339 l,
 \quad
 \frac{W}{a^3S}>
 \frac{.494(1-\epsilon l)-.445\epsilon(1.465+4.339l)}{1+.494a}
 >.4034-.135l.
\]
For the last inequality the numerator is positive in the stipulated range, so evaluate the worst denominator at \(a=.25\).

As \(aR_*(1+aR_*-ab)>1.6942\), T134 and B119 now give
\[
 \frac{19-r_*-S}{S}>
 \frac{1.6942}{b+\omega}\{a l+\omega W/(a^3 S)\}
 >.4797+.2108 l.
\]
The constant is minimized at \(\omega=.597,\ b=.25342\); the slope at \(\omega=.76,\ b=.25342,\ a=.22876\). Hence
\[
 S<2.02744,\quad lS<1.733,\quad \epsilon=1/(18+B-S)<.05892,\quad
 T<.10513,\quad a/b<.9682.
\]

## 2. A normal and width improvement

If \(\|N\|\ge .220\), R276's formula at the relaxed corner \(b=.254,\ a/b=.9682,\ \|N\|=.220\) gives \(T>.10560\) (even using \(m=.38724,c=.49647\) rounded down in (276.3)). This contradicts \(T<.10513\); consequently
\[
 \|N\|<.220,\quad M\prec1.938 I,\quad \Sigma=EYY^\top\succ .8236 I.
\]
For the bound on \(M\) use \(aM\preceq F_*(N)\) from R276 and the largest eigenvalue bound \(F_*(.220)\le .443128\). For \(\Sigma\), keep \(abM\succeq b^2(I+2N)/2.076\) inside \(I-N+abM\), rather than charging \(-N\) by itself.

R275's width argument at \(c=1.32,N_*=.220,m_*=.0298,D_*=.474\) gives \(t_4>1.06963\), the lower exponential estimate \(>1.5620\) and the upper \(<1.5381\) (use \(e^{c^2/2}<2.390\)). Here \(b E x_e\nu_e\ge b^2/2.076>.0298\) and \(E|x_e\nu_e|\le\sqrt{1.017(.220)}<.474\). Thus \(u>1.32\), \(p=au>.3019\) in every unit direction controlling the width.

This module improves only the inputs for the n=19 moving-frame test. It supplies no centering, derivative or scalar closure for that dimension. All arithmetic is substitution in the displayed one-variable bounds. Independent cold-read requested.
