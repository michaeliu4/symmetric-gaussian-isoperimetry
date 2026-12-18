# R281. Project through the normal defect, not the full displacement

**Scope.** At positive T133 contact on the 16/17 tie and \(n=21\), assume R280's inputs. Then the odd drift \(L=-\mathscr D\) satisfies
\[
 \lambda_{22}>1.54,\qquad\lambda_1>.865,\qquad
 E|\nabla g|^2\ \ge\ 1.535 E|g|^2\quad
   \text{for every odd field g with }EgY^\top=0.                  \tag{281.1}
\]
Here Y is position. In particular this applies to \(H_0=KY-\nu/(ap)\) for the least-squares choice of K. These are spectral estimates only.

## 1. One more row of the reciprocal lift

Use R278 §§1–3 with \(d=20,\ D=23,\ C_*=35,\ u_0=1.40,\ \beta=.81\),
\[
 \sigma=.54,\quad m=.46,\quad \delta=.00017,\quad
 \eta=.001,\quad\omega=2.50,\quad j=.0261 .
\]
We know \(u>u_0\) from R279 and \(\lambda_1>.81\) from R275. Here are all changed signs; in R278 §2 change the upper cutoff 58 to 61, keeping 7 as lower cutoff for the nonconstant comparison.
* The small T margin is \(>.001028\) at \(T=u_0^2\). For \(T\ge61\), the four coefficients at 61 of \(K-\delta T^3/.6-\delta(.254^2/8)T^2\) exceed \(.929,1.616,.0613,.000586\) respectively. The high-k multiplier bounded by .912 in R278 is here \(<.917\).
* The same \(D_2>0\) everywhere on \([7,61]\). For \(P=\mathcal H,\mathcal Y,\mathcal P\) with degrees \(j=3,4,6\), use R278 §2's displayed expressions with this row and expand \((1+z)^j P((r+s z)/(1+z))\). All coefficients are strictly positive; the smallest in each expansion exceeds the given number:
\[
\begin{array}{c|rrr}
 [r,s]&\mathcal H&\mathcal Y&\mathcal P\\\hline
 [7,19]&.2299&2.099&.08169\\
 [19,25]&.2299&18.85&4.585\\
 [25,61]&.4262&31.81&4.585
\end{array}
\]
* The R273 compression gives \(Et f^2<C_*\) since \(b^2+4(1+\sigma)<6.225\). The R278 §3 coefficients \(F,c,w\) satisfy \(F<-.0003027,\ c<.004112,\ w>.01584\), again with negative discriminant. This proves the first assertion of (281.1) using only the original spectral floor.

## 2. The residual Schur price bounds the high projection

This argument is dimension independent. Let the coordinate functions of the normal and position be regarded as operators \(\nu,Y:\mathbb R^n\to L^2_{\rm odd}\), write \(N=\nu^*\nu,\ F=Y^*\nu,\ Z=\nu^* L\nu,\ \Sigma=Y^*Y\succeq s_0I\), and take
\[
 \mathcal R=Z-N+bNF^{-1}N\succeq0,\qquad R=\operatorname{tr}\mathcal R .
\]
Here \(Z=EA^2\), \(F=EA+bN\succ0\); the nonnegativity is the odd projection in R193. Assume \(\lambda_1\ge\beta,\ \lambda_{n+1}\ge1+\sigma\), \(0<\beta\le1,\ \sigma>0\), and let \(P_+,P_-\) denote the projections after and onto the lowest n odd modes. Then
\[
 (\sigma+1-\beta)\|P_+\nu\|^2
 \le R+\frac{(1-\beta)^2}{4b}\|F\|=:\mathcal B,\qquad
 \|P_+Y\|^2\le \frac{b^2\mathcal B}{\sigma^2(\sigma+1-\beta)}.          \tag{281.2}
\]
Indeed \(Z-N\succeq(\sigma+1-\beta)\nu^*P_+\nu-(1-\beta)N\). The two remaining terms are exactly a square:
\[
 bNF^{-1}N-(1-\beta)N+\frac{(1-\beta)^2}{4b}F
   = b\big(N-\tfrac{1-\beta}{2b}F\big)F^{-1}
          \big(N-\tfrac{1-\beta}{2b}F\big)\succeq0 .
\]
Use \((L-I)Y=-b\nu\) for the second conclusion. No commutation is required.

For scalar odd g orthogonal to all position coordinates, the low fraction of its mass is bounded by \(\|P_+Y\|^2/s_0\). To see this, let \(U=Y\Sigma^{-1/2}\) be the isometry onto the coordinate plane. The square operator \(P_- U\) has least squared singular value at least \(1-\|P_+Y\|^2/s_0\), so \(P_-(I-UU^*)P_-\preceq (\|P_+Y\|^2/s_0)P_-\); take its norm. Thus componentwise
\[
 E|\nabla g|^2\ge\left[1+\sigma-\frac{b^2\mathcal B}{s_0\sigma^2}\right]E|g|^2.        \tag{281.3}
\]

With R280, take \(R\le \Gamma<.0103,\ \|F\|<.45330,\ \|N\|<.233,\ s_0=.847\). At \(\beta=.81\) we have \(\mathcal B<.02661,\ \|P_+Y\|^2<.00803\). Consequently \(Y^*P_-Y\succeq(.847-.00803)I\); testing the position equation against a unit first odd eigenfunction as in R278 §4 yields
\[
              1-\lambda_1\le .25342\sqrt{.233/(.847-.00803)}<.134 .
\]
Now use \(\beta=.865\) in (281.2–3) to get \(\mathcal B<.018535\), and the last coefficient in (281.3) exceeds \(1.5351\). This proves the remaining assertions.