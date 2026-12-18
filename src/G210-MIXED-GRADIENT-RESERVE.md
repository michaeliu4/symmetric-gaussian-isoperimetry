# G210. A reserve on mixed gradients without changing the field

Use the G209 hypotheses at k=16 with the same S98zzu bounds. We first have
\[
   \|R_h-.528I\|_{\rm op}^2<.52,\qquad |\Pi R_h^\top\nu|^2<.52.        \tag{210.1}
\]
Indeed let \(v,z=Kv,J,C,l,u\) be the metric notation of G209 and take \(r=.528,\ \lambda=.088,\ W=.52,\ z'=z-rv\). We use
\[
 L(t)=.8(1+.25t)^2/t+.2(2.25)(1+.25t),
 \qquad U(t)=(1+.25t)/.11925 .
\]
Here \(J\succeq L(C)\) by the same convex combination as S98zzu (with changed coefficients); \(J\preceq U(C)\) follows because \((1+bt)/(.477b)\) decreases with b. Multiply \(W|v|_J^2-|z'|_J^2\) by \(W-\lambda^2\) to get \(|Wv-\lambda z'|_J^2-W|z'-\lambda v|_J^2\). Use L and U respectively, and subtract 3.33 times the contraction completion of G209. After multiplying each coordinate by \(t(u-l)>0\), the quadratic
\[
  t(u-l)\big[L((W+\lambda r)v-\lambda z)^2-W U(z-(\lambda+r)v)^2\big]
       -3.33t(uv-z)(z-lv)
\]
has positive coefficients for its two diagonal entries and determinant in degree 3,3,6 Bernstein representation. The minima exceed respectively .357, .00265, .0001202 on the three intervals cut at \(.122,.32,.45,.897\). Conjugating back proves the operator norm estimate. The second inequality removes the multiple of the identity by tangential projection. This is a statement for the actual global regression of h, not an arbitrary moving choice of matrix.

Now in (209.2) one may replace the differentiated cost
\[
 \sum_i b\kappa_i(\partial_i g)^2/d_i
 \quad\text{by}\quad
 b\sum_i\frac{\kappa_i^2(\partial_i g)^2}{\kappa_i d_i+\delta_i}
                 +.52 b\,\max_i\delta_i                                \tag{210.2}
\]
for **any** nonnegative measurable local slacks \(\delta_i\), with zero-over-zero taken as zero. Indeed during the R167 Young step split \(R_h e_i\) into its tangential component and its normal component in the principal frame. Only the normal scalar enters the pairing with \(\partial_i g\); charge its square at \(\kappa_i d_i+\delta_i\) instead of \(\kappa_i d_i\), and return the excess by (210.1). The tangential contribution, the h-minus-g trace correction and the clipping debit all stay unchanged. No factor of dimension multiplies \(\max_i\delta_i\), since the sum of these particular squared entries is just \(|\Pi R_h^\top\nu|^2\).

For a derivative certificate it suffices to use a common \(\delta\) in the affected physical sector and debit \(.52 b\delta\) exactly there in its scalar comparison. At fixed t and positive constant \(\delta\), \(b\kappa_i^2/(\kappa_i d_i+\delta)\) is convex in b, so the usual chord argument is unchanged. At each physical point one can alternatively minimize the right-hand side on \(\delta\ge0\); an interior minimum solves \(\sum_i\kappa_i^2(\partial_i g)^2/(\kappa_i d_i+\delta)^2=.52\). The option is not an independent positive term: the debit at the same point is mandatory. It uses no derivative of \(\delta\) and preserves the trial itself.
