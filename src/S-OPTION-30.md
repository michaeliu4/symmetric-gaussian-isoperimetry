# S-OPTION-30. Tangent the harmonic overlap before the displacement estimate

**Uniform alternate transfer, not a terminal exclusion.** Under the S-OPTION-29 contact hypotheses in \(.22\le b\le.25\), assume the output of R271 and T270 row 2:
\[
 D\le.34,\quad \gamma\le.70,\quad k=\kappa\le.66,\quad
 \lambda\le.37,\quad t\le.69,\quad y\ge.76 .
\]
Then \(d\le46,\ \sigma=.49\) is available by T268, and
\[
 \boxed{\qquad k<.45,\qquad 1-y>.583\gamma D.\qquad}
\]
In particular the input bounds are met by S29, R271, T270. Use R271 notation with \(\kappa\) now denoted k (not the scaled variable of S29 or the moving ceiling of R271).

## 1. A harmonic tangent

Use R270–271 at their final parameter \(z_{\rm move}=0\); here \(z=\lambda/\gamma\) is instead the harmonic coordinate. Write
\[
 g=.486,\quad R=\gamma-g+1.514k/16,\qquad
 V=g^2/16+.25(.485+g/4)R+.308^2 k/16,\qquad
 A=.99 V+.0694\gamma+.81(.25)(.042)(k+\gamma).
\]
The argument at (271.3), without freezing k in V and A, gives
\[
 \gamma-X\le A+(.01772(2.082)\gamma-.0751)\lambda+.0169\sqrt{\lambda/2}.
 \tag{1}
\]
Indeed keep the ceiling .66 in the operator bounds, but use the true k in (271.2)'s V, and discard the favorable \(-2V\) when bounding P. The last coefficient at the terminal parameter is below .01683. This argument uses the terminal **bounds**, not any assertion that the terminal face is attained. In (1) with \(-v/(4D)\) added to the left one may improve .0751 to .0838 by R270:
\(.90(.066)+(.76/2+1/8)(.22)^2=.083842\).

Maximize A in k and complete in \(\sqrt\lambda\) in (1), increasing \(\gamma\) to .70 only in the coefficient of \(\lambda\). This gives
\[
 X\ge.771\gamma+.0385 ;
\]
the slope and intercept in the upper bound on \(\gamma-X\) are \( .22801375,\ <-.03875\). By T223,
\[
 z\ge f(\gamma)=\frac{1-\sqrt{1-2(.771\gamma+.0385)^2/\gamma}}{2}.
 \tag{2}
\]
This increasing convex function on \(.423\le\gamma\le.70\) is well defined by the positive discriminant at .70. Convexity follows by composition with a positive quadratic-over-linear function. Its tangent at .64 gives \(z>.868\gamma-.226\) (slope .86829…, intercept −.22582…). Also \(\gamma\ge.470\) implies \(\lambda>.10\) directly by (2).

## 2. The same overlap pays the normal loss

Since \(d\le(1.34-.76(.22)^2)/(.76\cdot .22)^2<47\), choose \(\sigma=.59\) for \(d\le33\), .49 otherwise. In the latter case \(D>.11\). To see this, if \(D\le.11,\ d\ge34\), then \(y<.82\) by \(1+D=b^2y(dy+1)\). Repeat T270 with \(Y=.82,D_0=.11,U=.69,l=.37\). Its four angular substitutions give \(m>.968,\ r<.240,\ J<1.40,\ j<1.08\); the last bound for \(d_0\) at \(J_*=1.40,j_*=1.08\) is below .866, whence \(y>.951-.866(.11)>.82\), impossible. In particular, by S29 (1),
\[
 R\ge r_*=\begin{cases}0,&\sigma=.59,\\ .047,&\sigma=.49,\end{cases}
 \qquad .11(g-.66/16)^2/(1-1.11g)>.04724.
\]
Thus \(\gamma\ge\gamma_-=g-1.514k/16+r_*\); for \(\sigma=.49\) this is \(>.470\), giving \(\lambda>.10\) by (2).

Use the physical gap on the same odd shell, V276.3 at zero shift. With \(K=1.136,\ s_*=1.016,\rho=.485,\ c\le.34(.66)/16\) as in R271, one has \(\delta<.039,\ \Psi>.105\). The coefficient of k after absorbing \(M_*-\gamma\) is at least
\[
 (1-1/64)^2-\tfrac1{16}\{.007+.59[2(1.016)(1.039)+.125]^2/32\}>.962 .
\]
Consequently (1) with its indicated improvement gives
\[
 \tfrac{\sigma}2(.96k+.10)
 \le .25-(.5-\sigma/4)\gamma+A+
 (.01772(2.082)\gamma-.0838)\lambda+.0169\sqrt{\lambda/2}.
 \tag{3}
\]
This upper expression decreases with \(\gamma\), since
\(.228014+.01772(2.082)(.37)<.5-.59/4\).
Use \(\gamma_-\) therein. For \(\sigma=.59\), bound the last two terms by \(.0169^2/[8(.0838-.01772(2.082)(.70))]\). For \(\sigma=.49\), they decrease for \(\lambda\ge.10\); take \(\lambda=.10\). The resulting upper bounds are affine in k. At \(k=.45,.66\) respectively their endpoint values are:
\[
 \begin{array}{c|cc|cc}
 \sigma&\multicolumn{2}{c|}{\text{upper, below}}&\multicolumn{2}{c}{\text{left side}}\\
 .59&.14994&.15842&.15694&.216412\\
 .49&.12842&.13732&.13034&.179732
 \end{array}
\]
This excludes \(k\ge.45\).

## 3. Tangent versus reciprocal

Now \(W\preceq.51I\) by S23 §2 at \(g=.486,\rho=.485\) (R271), \(c_*=.34(.45)/16\): the required ceiling is \(<.50960\). R255 gives \(\operatorname{Sym}(NF^{-1})\succeq.47 b I\), since \(1.016(2.082)(.51)/.22<9\). Use S29 §4's damped P with \(s_0=1.106,\ .47\) replacing .41, \(e=.45/16\), \(m=g[1-e/(g^2(1-c_*))]/\gamma\), and actual z. The result is
\[
 P+.25z/.636>.4025+.1666/\gamma+.4555 z .
\]
Indeed the three coefficients before rounding are .402551…, .166658…, .455514…. For \(z\ge.60\) the same bound on P alone implies \(P>.60\), so the T134 quotient is \(>.60\). Otherwise use \(P>z\) and (2) to get
\[
 \frac{1-y}{\gamma D}>
 \frac{.4025-.4555(.226)+2\sqrt{.868(.1666)(.4555)}}{1+.25/.636}>.583 .
\]
This uses one common tangent to the harmonic cost, not separate pressure or rank charts.
