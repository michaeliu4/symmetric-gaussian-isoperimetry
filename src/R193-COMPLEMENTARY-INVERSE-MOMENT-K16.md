# R193. Complementary inverse moment and a direct integrated price at 16/17

**Scope.** Use the T133 positive maximizing 16/17 contact of R192, i.e. its geometric, stability, dimension and moment hypotheses (including corrected R184a). We use R273's odd gap below; no pressure exclusion is assumed in this band. With \(d=n-1,\ a=1/Eu,\ b=\) positive pressure magnitude, write
\[
 \lambda=b^2,\ B=ab,\ y=a/b,\ q=s^2=\operatorname{tr}A^2,\ Q=Eq=1-B-\Lambda,\ 
 \Lambda=b^2L,\ bT=E\operatorname{tr}A(A-a\Pi)^2,\ \ell=L/T .
\]
Then
\[
 \boxed{ 0<T,\qquad \ell<.870 .}
\]
In the sector \(0\le\ell\le.390\), the **unmodified** G196a option is sufficient:
\[
 \boxed{\quad .2401\Lambda\le E\frac{G}{2q+7H+31.46G/(\mathcal M-z^2)}.\quad}          \tag{193.1}
\]
Here \(\alpha=A/s,\ z=a\operatorname{tr}\alpha,\ H=(1+s)(s-1)^2,\ \theta=\operatorname{tr}A^3/q,\ \Gamma=A^2-\theta A,\ G=|\Gamma|^2\), with \(\mathcal M\) any upper bound on \(da^2\) and the quotient defined as zero if \(G=0\) or \(\mathcal M=z^2\). The scalar and derivative supplies remain separate. There is no simultaneous charge of (193.1) with any other directional selector. **No integrated claim is made here for \(.390<\ell<.870\).**

We use \(16\le d\le47,\ .25<b<.25342=:p_+,\ .5\le y\le .98614,\ da^2<1.318,\ \ell<.900\) by R184–185, R188–189, R266. Set
\[
 M=EA,\ S=E\nu\nu^\top,\ P=I-S,\ F=M+bS,\ Z=EA^2,\ 
 \mathcal U=Z-MP^{-1}M,\ \mathcal R=Z-S+bSF^{-1}S,\ R=\operatorname{tr}\mathcal R,
\]
\[
 D_*=da^2-1+B,\quad V_A=E|A-a\Pi|^2=D_*-\Lambda.
\]
Use \(M\succeq.477bI,\ M\succeq.486bP,\ Z\preceq .73 M,\ S\preceq.73 F\) by S98zzr §1 and S98zzt, and \(\operatorname{Sym}(MP^{-1})\succeq.477b I\) by R192 §1. R273 and S98zzv (V.2) give
\[
             0\preceq\mathcal U\preceq (2+d/16)\mathcal R .                 \tag{193.2}
\]

## 1. Retain both the pressure inverse and its complementary moment

Put \(C=M^{-1/2}ZM^{-1/2}\). Its eigenvalues \(c_i\) lie in \([gb,.73]\), where \(g=.486\), since \(C\succeq M^{1/2}P^{-1}M^{1/2}\). Give \(v_i=c_i/b\) mass \(bm_i\), where \(m_i\) is the diagonal entry of M in this basis, and denote the unnormalized sum by I. Then
\[
 I(1)=(1-B)/y,\quad I(v-y)=-\Lambda,\qquad I((v-y)^2)\le T,
\]
\[
 \Phi=I((v-y)^2/(1-\lambda v)),\quad
        L+\eta R/\lambda\le \Phi\le \frac{T}{1-.73 b},\qquad
 \eta=(1-B)^2(1+.465\lambda)^2 .                                      \tag{193.3}
\]
These are the operator Cauchy and inverse-tangent identities of S98zzw §1, not its small-pressure constants. Explicitly use the A-moment Schur complement \(E\operatorname{tr}A^3\ge\operatorname{tr}(ZM^{-1}Z)\), and
\((1-B)^2\operatorname{tr}(\mathcal K(Z)-S)=\lambda(\Phi-L)\),
where \(\mathcal K(Z)=M^{1/2}C(I-bC)^{-1}M^{1/2}\). At \(Z-\mathcal R\), \(\mathcal K=S\), and its ordered inverse tangent gives the lower trace estimate using \(\operatorname{Sym}(SF^{-1})\succeq .465bI\) by S98zzq.

The complementary decomposition is exact:
\[
 V_A = I((v-y)^2/v) + a^2\operatorname{tr}(P-M Z^{-1}M),\qquad
 a^2\operatorname{tr}(P-M Z^{-1}M)\le (y/.477)^2(2+d/16)R .             \tag{193.4}
\]
Indeed expand the scalar fraction, using \(MZ^{-1}M=M^{1/2}C^{-1}M^{1/2}\). At \(MP^{-1}M\) the tangent to the matrix inverse bounds
\(P-M Z^{-1}M\preceq P M^{-1}\mathcal U M^{-1}P\). Now apply (193.2) and \(\|P M^{-1}\|_{\rm op}\le1/(.477b)\) by the symmetric-part floor. In particular this cost and the inverse-pressure gain use **one and the same** R.

With \(h=.73/b\) use the chord, for \(g\le v\le h\),
\[
 \frac1v\le\frac{1}{\lambda gh}
       \left(1-\frac{(1-\lambda g)(1-\lambda h)}{1-\lambda v}\right).
\]
The difference is \((v-g)(h-v)/(gh v(1-\lambda v))\). Consequently writing \(r_N=R/(\lambda T)\) we have
\[
 \frac{V_A}{T}
 \le\frac{1-(1-\lambda g)(1-.73b)(\ell+\eta r_N)}{.73bg}
         +\frac{(2\lambda y^2+1.318/16)r_N}{.477^2}.                     \tag{193.5}
\]
The first numerator is nonnegative by (193.3).

## 2. Excluding the high-ratio endpoint, without a selector

Assume \(\ell\ge.870\). Then \(R>.386\Lambda\). To verify this use R266 §§1–3 with \(r_0=.386\). Changes: \(E\ell_{\rm disp}/\Lambda\le3.78/(.0625\cdot.870)<69.52\) by the R265 estimate, so the two tail terms cost at most .01160 instead of .01134 (\(.01134(69.52/68)<.01160\)). Test \(c=.73\) even on the last y-interval; no pressure refinement there is needed. The first three rows of R266's final table are unchanged upper bounds, since the formulas after Young are nondecreasing in \(r_0\) at each corner. On the last interval \([.932,.98614]\), with \(w=.127,\ D=1.386,\ \tau=.73p_+\), the three \((Q_W,D_W)\) bounds rounded up at \((\Gamma,X)=(0,0),(\tau D,0),(\tau D,\tau D)\) are
\[
 (.14720,.05082),\quad (.19113,.17812),\quad (.19155,.17812).
\]
Using \(m=.01971\) in (266.1) therefore gives \(2\mu e+mv<.13024\). All rows contradict \(R/\Lambda\le.386\), since \(.52956-.01160-.13024>.386\).

Use \(\eta\ge(1-p_+^2(.98614))^2(1+.465(.25)^2)^2>.929\) in (193.5), bounding \(\lambda\) above by \(p_+^2\), b above by \(p_+\) in the numerator and below by .25 in the denominator. The resulting expression has negative \(r_N\)-coefficient; substituting \(\ell=.870,\ r_N=.386(.870)\) yields \(V_A/T<1.059\). This contradicts \(D_*/T>1/.88\) from (192.3), since \(1.059+.0646(.90)<1/.88\).

## 3. The other end: a direct two-dimensional price

Put \(V=V_A/T\). By G196's cubic (196.1) with floor .477 and by (193.2–3),
\[
 V\le 1/.477+(2y/.477-1)(2+d/16)\lambda
       \big(1/(1-.73b)-\ell\big)/\eta
 \le \bar V(\ell):=1/.477+.740(1.228-\ell).
\]
In fact \((2y/.477-1)(2+1.318/y^2)<10.60\) on \([.5,1]\) by differentiation, \(\eta>.926,\ \lambda<.0646\). This comparison is an alternative to (193.4), not a simultaneous additional debit of R.

Let \(Y=z\alpha-a\Pi,\ t=\sqrt{1-B},\ \gamma=EG/(\lambda T),\ r=\sqrt{1-k/T}\), with k and j as in (192.2). Write \(h_*= \ell+r\sqrt{\ell/.935}\). We have \(0\le\gamma\le.62\) by R271 since \(3.2\gamma\le 1.915+.0561(.254)(1.883)\); also \(0\le r\le1\) and
\[
 \frac jT\le J_*=
 (1+.116)\frac{2}{1.6825}[1.915(1-r^2)-3.2\gamma+.222h_*]
       +(1+1/.116)\frac{.38^2}{.935}r^2 .
\]
In the denominator W of (193.1) put \(W|Y|^2=0\) on the singular set. As in G196a, \(|Y|^2=da^2-z^2\le\mathcal M-z^2\) and \(E q |Y|^2\le Q V_A\). Therefore
\[
 E W|Y|^2/T\le 1.963 V+.740 h_*+2.033\gamma =: C_* .
\]
Indeed \(H\le(1.20/.967)(s-t)^2(s+t)+12(1-t)^2\) and \(E(s-t)^2(s+t)/(\lambda T)\le h_*\). Bound \(2(1-B)+84(1-t)^2<1.963\) at \(B=.03125,.0646\) by convexity, \(8.4(.0646)(1.318)/.967<.740\), and \(31.46(.0646)<2.033\).

If (193.1) fails, the V117 signed pairing in (192.2), Cauchy in **both** the W-weight and the unweighted metric, and Young give
\[
 (1-.0646\ell)^2
 \le 1.287\left[
 .929(.2401)\ell C_*+.071 V\gamma+\frac{.0646\ell}{.287}J_*\right].      \tag{193.6}
\]
Indeed \((E\Gamma:Y/(bT))^2\) is at most the minimum of \(.2401\ell C_*\) and \(V\gamma\). Replace V by \(\bar V(\ell)\); the RHS increases with \(\ell\in[0,.390]\) for fixed \(r,\gamma\) starting at the actual \(\ell\): \(J_*\) is nonnegative and increasing, and
\[
 .929(.2401)(1.963)(\bar V(\ell)-.740\ell)-.071(.740)(.62)>0 .
\]
Take \(\ell=.390,\ \bar V\le2.717,\ h_*\le.390+.646r\). Subtracting the right side from the left gives at least
\[
       .0208-.0751r+.1191r^2+.0037\gamma>0,
\]
an elementary contradiction by the quadratic minimum. This proves (193.1), without using any additional Gauss, derivative or normal-column reserve.
