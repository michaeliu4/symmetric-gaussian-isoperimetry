# R280. Couple the inverse and the damped exterior budget before optimizing the aperture

**Scope.** Work at a positive T133 contact on the 16/17 tie, with the hypotheses and moment inputs of R192–194 (not R194a's numerical selector) and R279. Use S98zzzd notation
\[
 d=n-1,\quad a=1/Eu,\quad B=b/a,\quad \epsilon=a^2,\quad
 S=E|Y-\nu/a|^2=d+B-1/\epsilon,\quad D_*=\epsilon S,\quad
 p=au,\quad l=\Lambda/(\epsilon^2 S),\quad v=E(p-1)^2/(\epsilon^2 S).
\]
Here \(Y\) is the ambient position and \(.25083<b<.25342,\ a<x_{\rm ref}<.25\).
Use \(N=E\nu\nu^\top,\ F=EY\nu^\top,\ M=F/a,\ Z=EA^2,\ \Sigma=EYY^\top\). At \(n=21\) the following simultaneous necessary bounds hold:
\[
\begin{gathered}
 .21736<a<.2374,\quad .04724<\epsilon<.05636,\quad 1.056<B<1.166,\quad
 S<3.325,\quad \epsilon S<.1874,\quad p>.304,\\
 N\prec .233 I,\quad .511(I+2N)\prec M\prec2.086 I,\quad
 .847 I\prec\Sigma\preceq1.017I,\quad N\preceq.73a M,\\
 \Lambda<.00646,\quad vS<1.125,\quad
 \Gamma=b\operatorname{tr}(N-aF)F^{-1}(N-aF)<.0103,\quad
 \max\{E(1/p-1)^2,E|\nabla(1/p)|^2\}<.01075 .
\end{gathered}
\]
No exclusion is asserted.

## 1. Two opposite constraints on the same reciprocal

The first part applies without \(n=21\), for \(18\le n\le48\). Use \(R=\operatorname{tr}(Z-N+bNF^{-1}N)\ge0\) and write \(L=\Lambda/b^2\), so that \(\Gamma=\Lambda+R\). Do not confuse \(L/T\) with l. With \(A=d\nu,\ q=\operatorname{tr}A^2,\ bT=E\operatorname{tr} A(A-aI)^2\), the proof of R192 §1 gives
\[
 T<.88 D_*,\qquad T\le .612 D_*+.332 L .
\]
For the second retain its penultimate bound \((1-C)T\le .35 D_*+J L\): induction is unnecessary, \(C=1.915/(12.8\cdot .35)\) and the displayed bracket there is \(J<.19006\).

Use R193 (193.3), T134 (134.2) and \(Z\preceq .73 EA\) from S98zzt. If \(c_i\le .73\) are the compressed curvatures and \(m_i\) their mean-shape masses, then
\[
 \Lambda+.929 R\le b\sum_i m_i\frac{(c_i-a)^2}{1-b c_i}
       \le \frac{b^2 T}{1-.73b},
 \qquad
 b W(1)\ge .471(\Lambda+.929 R).
\]
Indeed \((1-ab)^2(1+.465 b^2)^2>.929\), and \((1-bc_i)/(1+c_i)>.471\). Apply the damped exterior of T134 and B119 with \(.597<\omega<.76\) to the second inequality, retaining the independent \(\Lambda\) in the exterior intercept:
\[
 (b+\omega)(.25-a)>
 \Lambda+\frac{.471\omega}b(\Lambda+.929 R).
\]
Using \(\Lambda+.929 R=.929\Gamma+.071\Lambda\), the two inequalities imply
\[
 \boxed{\quad
 \Gamma\le\min\{.052D_*+.37\Lambda,\quad .826(.25-a)-.82\Lambda\}.
 \quad}                                                        \tag{280.1}
\]
Use \(b=.25342\) in the first upper coefficients. The coefficient of \((.25-a)\) is bounded at \(b=.25342,\omega=.597\), and the subtracted coefficient of \(\Lambda\) is minimized at \(b=.25083,\omega=.76\).

R193 gives \(L<.870T\). In addition, if \(L>.390 T\), R194 §1 gives \(R>.37\Lambda\), since \(\min(.386,.3993-.0101/.390)>.37\). This is an analytic consequence of the R266 polarization, not a use of the selector. Consequently
\[
 \boxed{\quad
 \Lambda<.04917D_*,\qquad
 \Lambda<\max\{.02205D_*,\ .350(.25-a)\} .
 \quad}                                                        \tag{280.2}
\]
For \(L\le .390T\) use the first branch of this maximum. Otherwise the exterior estimate gives the second by
\((b+\omega)/(1+.471\omega(1+.929\cdot.37)/b)<.350\), taking \(\omega=.76,\ b=.25342\).

## 2. A sharper Cayley covariance constant

Here is a useful change to the paired proof of S98zt §2. For \(y,z\ge0,\ 0<a\le.25\) consider
\[
 \frac{(1+y)^2(1+z)^2}{16}
 \frac{(2+a-y-z-ayz)_+}{(1+ay)(1+az)}.
\]
Hold \((1+y)(1+z)=(1+t)^2\) fixed instead of \(y+z\). Both \(y+z+ayz\) and \((1+ay)(1+az)\) are then minimized at \(y=z=t\) by AM–GM. Thus the expression is at most
\[
 \frac{(1+t)^4(1-t)_+}{16}
              \frac{2+a(1+t)}{(1+at)^2}<.328 .
\]
For \(t\ge1/3\) the second factor is \(\le2\); maximize the first at \(t=.6\). Below \(1/3\) bound the first at \(1/3\) and the second by \(7/3\). This replaces the coefficient .445 used in B185 and S98zzze by .328 with no change in hypotheses.

## 3. Specialize to d=20

From \(D_*\ge0\), \(a>.21736,\ B<1.166\). The normal cap and \(u>1.40\) follow from R279. To show \(a<.2374\), assume otherwise. Then \(B<1.068,\ S<5,\ \epsilon<1/16\). Since \(D_*<.314\), (280.2) gives \(3-Eq=2+ab+\Lambda<2.080\). For \(C=EA+aN\), R27 and covariance give \(C/b\succeq [1/g+(2/g-1+1/B)(.25083/g)^2/1.017]I\), where \(g=3-Eq\). At \(g=2.080,\ B=1.068\) this implies \(C/a\succ.494 I\) by \(B>4(.25083)\).
The S98zzze §1 dimension-aware Cayley argument with \(d=20\) gives
\[
 \frac{E|Y_C-EY_C|^2}{\epsilon^2S}
 \le \frac{2(1.068)+1/16+[(40+12)/16+4]l}{2-(1.068+10)/16}
 <1.681+5.55l,\qquad
 \frac{W(1)}{a^3 S}\ge
 \frac{.494(1-l/16)-.328(1.681+5.55l)/16}{1+.494/4}>.409-.129l ,
\]
where \(Y_C=2a(\widetilde A-aI)(\widetilde A+aI)^{-1}\) for \(\widetilde A=A+a\nu\nu^\top\). Use \(l<.792 B^2\) to see positivity. Thus with \(aR_*(1+aR_*-ab)>1.791\), T134 and B119 yield
\[
 \frac{5-S}{S}>\frac{1.791}{b+\omega}[a l+\omega(.409-.129l)]
 >\frac{1.791\cdot.597\cdot.409}{.851}.
\]
This implies \(S<3.303\), whereas \(S=20+b/a-1/a^2\) increases in a and exceeds 3.313 at \(a=.2374,\ b=.25083\). This proves the claimed upper bound for a and the stated ranges for \(\epsilon,B,S,\epsilon S\).

In (280.2) split at \(a_0=.23156\). Below it, \(.04917D_*\le .04917(20a_0^2+.25342 a_0-1)<.006446\), and the same upper bound applies after division by \(a^4\) with the right side divided by \(a_0^4\), since \((20a^2+.25342a-1)/a^4\) is increasing up to \(a_0\). Above it use \(\Lambda<\max(.02205\cdot.1874,.350(.25-a_0))\le.006454\). Thus \(vS\le\Lambda/(2a^4)<1.125\), using ordinary centered stability. From (280.1), take .62 of the first bound and .38 of the second; the \(\Lambda\)-term is negative, so
\[
 \Gamma\le .62(.052)(20a^2+.25342a-1)+.38(.826)(.25-a)<.0103
\]
by convexity and the endpoints .21736 and .25. As \(E(p-1)^2\le\Lambda/2<.004\), the reciprocal argument of S98zzzd §1 and S98zzza §2 yields
\[
 \max\{E(1/p-1)^2,E|\nabla(1/p)|^2\}
 \le\frac{2\Gamma}{4\cdot.996(1-\sqrt{.73b/(2\cdot.996)})^2}<.01075 .
\]

Finally \(g<2.06663\), so \(M\succeq B(I+2N)/g\succ .511(I+2N)\) by \(B>.25083/.2374\). For the upper estimate \(a M\preceq F_*(N)\) from R276, with \(\|F_*(N)\|<.45330\) at \(b=.25342\) and \(\|N\|=.233\). Also \(\Sigma=I-N+ab M\succ[1-.233(1-.25083/.73)]I\) by S98zzt. This proves all the claimed estimates.