# V220. Lower displacement at the 15/16 tie

Assume R296, \(21\le n\le25\), with \(c=x_{\rm ref}\in(.2495,.2581)\), \(r_*=1+c^{-2}-b/c\in(15,16)\). **Before** any sharpened spectral return,
\[
 S>.165(n-r_*),\qquad a>.2049,\qquad B<1.28.
\]
With the additional hypothesis \(L\le1.225T\), \(S>.182(n-r_*)\) and \(a>.2056\). These are aperture bounds, not exclusions.

## The relative R192 transfer

The closer of the two reference spheres is essential here: instead of using a dimension cap from a previous pressure band, retain the pressure tilt in the radial tangent and \(a/c<.2386/.2495\) in the radius discrepancy. This version corrects an extra \(a/c\) in the earlier final identity; the analogous R192 coefficient bound stays valid by \(a\le c\). Write \(q_0=1-ab>.937,\theta=\operatorname{tr}A^3/q,\ w=J(\sqrt q,\sqrt q)/b^2,\ j=J(\theta,\theta)/b^2,\ z=E|A^2-\theta A|^2/b^2,\ H_*=E(\sqrt q-\sqrt{q_0})^2(\sqrt q+\sqrt{q_0})/b^2\), with R296's remaining notation. R296 gives \(L\le T/(1-b)\le1.355T\). Use \(T\le.604D+.320L,\ w\le T/.93,\ H_*\le L+\sqrt{Lw}\) by R296, R176 §1. Thus in the two cases respectively
\[
 (T,L,H_*)/D\le (1.067,1.446,2.736),\quad(.994,1.218,2.362).
\]
Writing \(T_+\) for the first entry, for \(0\le h\le 1/q_0\)
\[
 E[(\theta-a)(1+h(q-q_0))]/b\le T_+D/q_0 .
\]
Indeed at the right endpoint this is \((T-abL)/q_0\). At the left use S98zy §2 or Rank R192 (192.4): after multiplying by \(q_0\) an upper bound is \(\sqrt{(D-b^2L)z}+\tfrac b2\sqrt{Lj}\), by the signed Gauss identity. Use the centered angular estimate of R296 §3 (R271 with V217's .075):
\[
 \sqrt j\le\sqrt{(2/1.6725)[1.915T-3.2z+.262(.634+1.1\cdot.075)H_*]}+.395\sqrt w.
\]
Cauchy bounds the previous sum by
\(\sqrt{(D/3.2)[1.915T+.262(.634+1.1\cdot.075)H_*]}+.395b\sqrt{Lw}/2\),
less than \(.961D,.916D\) in the two cases. This proves the claim by affinity.

Use Rank R192 §§2–3 with \(g_a(q),\ F_a(q),\ \mathscr D(a)=g_a(1-ba)\) as there. The constants now give
\[
 .1335(c-a)\le\mathscr D(c)-\mathscr D(a)
 \le .129 b T_+D/.937 + b^2(.177L+.170H_*).
\]
For clarity these are the checks needed for the changed interval:

* S98zy's \(E_1\gamma\) at \(q\ge2\) is bounded by
\(.262[\sqrt{1/3}+2(.262)(2/3)+2\sqrt{2}/3]<.49\); the global \(F_a\)-tangent therefore applies. The two flat integrals of \(t^2/2,t^3/3\) against \(e^{-1.932t^2/2}(1-.2591 t+.2591^2t^2/2)\) are below .17611, .12843, respectively, giving the .177, .129 prices. R238's all-r coefficient \(1+2aw\) gives domination by \(e^{-.139w-w^2/2}\) with w the integration variable: the optimized logarithmic surcharge \(\log(1+2v)-1+1/(1+2v)\) has derivative at most \(1/2\) for \(v=aw\), and \(b-a/2>.139\).
* Thus the q-tangent remainder of \(g_a-a F_a\) is bounded by that of \(\int e^{-(1+q)w^2/2}(1-.139w+.139^2 w^2/2)\,dw\). Divide by \((s-\sqrt{q_0})^2(s+\sqrt{q_0})\). Write \(v=\sqrt{1+s^2}\) and \(U=1.3917\), so \(U<\sqrt{1+q_0}<1.397\). By R238, the result is at most
\[
 (1+s)\left[1.253315\left(\frac{2U+v}{2U^3v(U+v)^2}+
 \frac{.139^2}{2}\frac{2U^3+4U^2v+6Uv^2+3v^3}{2U^5v^3(U+v)^2}\right)
 -\frac{.139}{1.397^4 v^2}\right]<.170.
\]
For the last assertion put \(s=2t/(1-t^2),v=(1+t^2)/(1-t^2)\) and multiply .170 minus the displayed expression by \((1+t^2)^3[1+U+(1-U)t^2]^2\). In degree ten the Bernstein coefficients are bounded below, in order, by
\((.273,.133,.055,.032,.071,.206,.505,1.077,2.084,3.595,5.44)\) by expansion.
* For the curvature tangent at \(s=\sqrt q\le3\), the R156 concavity also follows directly: for \(p_\xi=t/(1+\xi t)\), \(U_i=\int_0^t p_\xi^i\), one has
\((U_2^2/p_\xi)'\le20 U_3/9\) (prime here is t differentiation). Indeed substitute \(p_\xi(r)=v p_\xi(t)\); writing \(z'=\xi p_\xi(t)\), the claim is that \((\sum_{k\ge0}2(z')^k/[(k+2)(k+3)])^2\) majorizes \(\sum_{k\ge0}2(k+1)(6-k)(z')^k/[9(k+3)(k+4)]\), true coefficientwise (check just \(k=0,\ldots,5\)). Integration by parts against \(e^{-bt-t^2/2-qU_1}\) gives \(q\int U_2^2\le(20/9)[q/(1+q)]\int U_3\le2\int U_3\) in this weight. Thus \(\partial_\xi^2g_\xi(q)\le0\). For \(s>3\), use the same R192 tail charge, replacing \(2a/(3s^2)\) by \(2(.239)/(3s^2)\); \(.812/s+2(.239)/(3s^2)<.019(s-\sqrt{q_0})^2(s+\sqrt{q_0})\), leaving ample room after .117.
* R270 gives \(-g'_\xi(1-b\xi)>.16725\). The R192 §3 Jensen bound on the other derivative term, for \(\xi\le.2581\), is
\[
 F_\xi(1-b\xi)\ge\frac{.932}{6(1+.998\xi)^2}
 \exp[-1.33(.262)+.2591\xi+.932(3.323)\xi/(3+4.063\xi)]>.09029.
\]
The log derivative is negative and the cubic Taylor lower bound at the right endpoint suffices. Together these give \(\mathscr D'>.1335\).

Consequently \(c-a<.660D,.586D\) respectively, and
\[
 a^2(n-r_*)=D+(c-a)\frac{1+a/c-ab}{c}
       <D+7.594(c-a).
\]
This proves the displacement claims. Use \(S=d+B-1/a^2\) with \(b<.262\), the smallest resulting a being at \(n=25\), for the remaining scalar bounds.
