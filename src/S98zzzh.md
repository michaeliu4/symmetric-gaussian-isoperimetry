# S98zzzh. Trading low modes for inverse-frame coercivity at effective n=23

**Scope.** Positive T133 maximizing contact at the 16/17 paired hazard, effective \(n=23\), with the same smooth compact convex core, ordinary and spare-line stability as S98zzzg. We exclude just this rank, using the spectral row of R283, the R284 geometric aperture and V200–201. The new spectral test permits a larger portion of the frame energy to remain in the inverse square on the low-support side.

## 1. Geometric and signed inputs

Use S98zzzg notation throughout except that \(d=22,\ S=22+B-a^{-2},\ D_*=\epsilon S,\ D=1+D_*+L-p^2\). From R284 and V200, simultaneously,
\[
\begin{gathered}
 .25083<b<.25342,\quad .21367<a<.2324,\quad .04565<\epsilon=a^2<.05401,
 \quad 1.079<B=b/a<1.187,\quad D_*<.24711,\quad p>.288,\\
 \|K\|\le2.78,\quad \|K^{-1}\|\le2.344,\quad
 |\Pi K^\top\nu|\le1.37,\quad |\Pi K^{-1}\nu|\le1.172 .
\end{gathered}
\]
As usual \(\epsilon B=ab>.0535,\ \epsilon B^2/4<.01606\). From R192 and R266,
\(2v\le l<.792 B^2,\ v<.559,\ 1.93<E\ell^2/S<2.02,\ \xi=EF\ell/S\ge0\), the last two as in S98zzzc §3. Use
\[
 (\alpha,\beta,\sigma)=(.85,.17,.90),\quad r=1+BL/4,\quad
 \theta=2(\sigma-r^{-2})/B,\quad
 h_5=(4/5)^4,\quad \eta=\min(h_5 L_+^5,L_+).
\]

For the signed two-mean comparison take \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), \(c_i=E(p^i\phi)/(\epsilon S)\). Retain the improvement in \(B\) when maximizing \(p^2/r^2\): on \(L\ge0\),
\[
 p^2/r^2\le\frac1{1.079(1-1.079\cdot1.248/4)}<1.398 ,
\]
and on the other side drop to \(1.248\) using \(r\ge1+1.187L/4\). Thus
\((p-1)/(2pr^2)<.104\). The second coefficient is
\[
 (p-r)[1/r+(1+r)/(2r^2)]=(p/r-1)(1.5+.5/r)<.366:
\]
for positive \(L\) use \(r\ge1\); for negative \(L\), \(r>.65,\ p/r\le\sqrt{1.248}\). The factorization of S98zzzc–d gives \(c_2>-.089\) and
\[
 \tfrac12(c_1+c_2)
 <\tfrac{.104}2(.559+1.187^2\cdot2.02/16)
    +(1.5+.366)1.187^2\cdot2.02/16-.375\xi <.371-.375\xi.
\]
After using the \(2\beta B\epsilon S EpL\) radial credit just once, the combined normalized cost is bounded by
\[
 .85\max\{.089^2,(\,.371-.375\xi\,)_+^2/.75\}+.17(1.252\xi-\xi^2)<.157.
\]
Here \(B(1+1.01\epsilon)<1.252\), and on the positive-part branch the two nonconstant coefficients are negative. We charge \(.042 EL^2\) globally, strictly above cost since \(2(.248)(.157)/1.93<.041\).

## 2. Keep the derivative rebate of the multiplier

Apply R283 at d=22 with \(\lambda=1.58,\ \beta_0=.853\), and the R281 projection notation used in S98zzzg. For the x-orthogonal \(H_0=Kx-\nu/(ap)\) we may take the same low fraction estimate \(q_0\) with \((\lambda-\beta_0)q_0<.00562\), by R283 §3. Put
\[
 x_0=L_-=\max(-L,0)<1.166,\qquad G_0=.30 x_0^2,\qquad m=\sqrt{.83}(1-G_0).
\]
In S98zzzg §2 use Young coefficients \(3,1.5\) instead of \(7/3,1.75\) on the low projection of \(mH_0\); hence the surviving constant is at least \(\lambda-3(.00562)>1.56\). Exactly,
\[
 \begin{aligned}
 E m^2|\nabla H_0|^2
 &=E|\nabla(mH_0)|^2+E m\mathscr D m\, |H_0|^2,\\
 m\mathscr Dm
 &=.83(1-G_0)[4G_0+1.20 B\epsilon x_0(p-1)-2.4\epsilon D]\mathbf1_{L<0}.
 \end{aligned}
\]
There is no distributional mass at zero. The two nonconstant powers of \(G_0\), including the \(4G_0(1-G_0)\) term, give the potential
\[
 .83[(4-2\lambda)G_0-(4-\lambda+1.5(\lambda-\beta_0))G_0^2]
 \ge .209 x_0^2-.263 x_0^4 .
\]
On \(L<0\) use \(D\le1.248-p^2-x_0\). The remaining derivative cost is bounded below by
\[
 -.108(1.248-p^2)+.052 x_0
\]
because \(2.4(.83)(.05401)<.108\) and
\(.83(.04565)[2.4-1.20(1.187)(.712)]>.052\); this lower bound is nonpositive, so retaining the factor \(1-G_0\) is harmless. In S98zzzb §2 the two coefficients after the local Young choice j can therefore be taken as
\[
 \begin{aligned}
 R&=.17+.498x_0^2-.0747x_0^4-jp^4D/r^6,\\
 \tau&=.2948+.0535/p-.01606/j
 -.108(1.248-p^2)\mathbf1_{L<0}
 +.052x_0+.209x_0^2-.263x_0^4 .
 \end{aligned}
\]
In particular R keeps \(1-m^2\) exactly before Young. The potential is a lower bound inside the integrated inequality and is not asserted separately pointwise for arbitrary fields.

## 3. Central signs

Take the quadratic form in S98zzzg §4 with \(U=V=0\), \(h_5\) as above, changing the centering debit from .039 to .042. Use \(2/\epsilon>37.03,\ B(1-B/2)>.48251\). The same square brackets in G, with \(\lambda_+=L_+\), are bounded below by
\[
 (38.485-B_1/p_{\min})\lambda_+^4
 -[9.21+2B_1(t_*-1)/p_{\min}]\lambda_+^3
 -20(t_*-1)\lambda_+^2
\]
since \(2/.05401+20(1.079)^2/16>38.485\). In the pressure comparison \(B_0\le B\le B_1,\ 1+D_*\le t_*\) use the consecutive endpoints
\[
 (1.079,1.090,1.096,1.101,1.106,1.115,1.13,1.14,1.15,1.16,1.17,1.187)
\]
and bounds, in the same order,
\[
 (1.248,1.248,1.235,1.224,1.214,1.195,1.164,1.144,1.125,1.106,1.088)
\]
by monotonicity of \((22+B)b^2/B^2\). Use the pointwise j choices and the optional sector \(p_{\max}<r_{\min}\) of S98zzzg. On a negative-L rectangle the uncharged part of R is increasing in \(x_0\); use separate extrema in the potential \(\tau\). Both denominators are positive on the accepted boxes.

Here are the counts of nonempty rectangles in the rational replay. A dash means \(p\le1.323\), automatic at \(L\le.5\).
\[
\begin{array}{c|cc|rrrrrrrrrrr}
 L &p_{\min}&p_{\max}&&&&&&&&&&&\\\hline
 [-.42,-.28]&.91&-&98&127&49&29&22&12&4&2&1&0&0\\
 [-.28,0]&.82&-&59&61&54&50&44&40&31&25&24&24&23\\
 [0,.38]&.82&-&63&66&58&49&51&53&40&37&31&30&29\\
 [.38,.40]&1.015&-&11&9&7&7&7&7&5&4&3&3&3\\
 [.40,.50]&1.015&1.15&37&36&26&22&20&16&12&12&10&9&9
\end{array}
\]
The first row suffices since \(p\ge.91\) implies \(L\ge.91^2-1.248>-.42\). The four recorded signs as in S98zzzg exceed \(.001645,.004835,.3732,.003040\), respectively.

## 4. Delayed tail

Take \(L\ge5/4,\ U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\).
Use \(j=.4\) for \(p\ge1\), .54 for \(p\le1\). Indeed
\[
 p^4D/r^6\le(4/27)[1/(1.079(1-1.079\cdot1.248/4))]^3<.405
\]
and \(p\le1\) gives at most \((L+.248)/(1+.26975L)^6<.263\). Thus \(\tau\ge\tau_0+.0535/p\), with \(\tau_0=.254,.265\), respectively. The column bound is
\[
 0\le2(1.37)(.90-r^{-2})+1.172B(.90)\le m_*=3.719-2.74/(1+.29675 L)^2 .
\]
Using S98zzzg §5 with these constants gives as lower bound after the same \(p^2\) multiplication
\[
\begin{aligned}
 &(7.868-.253/p)J^2+p^4[(6.295-.282/p)L^2-.68D]-.042p^2L^2\\
 &\quad-1.627|I|\sqrt D-.125 I^2D/(\tau_0+.0535/p)\\
 &\quad-[1.409p^4D/(1+.26975L)^6+2.731m_*p^2\sqrt D+p^6m_*^2]/4.6.
\end{aligned}
\]
Here \(.17(1.187)+.34(1.187)(.248)/(5/4)<.282\). For \(p\ge1\), \(|I|\le1,\ |I|\le.68L\) and \((L+1.248)m_*^2/L^2<8.18\) by its value at \(5/4\) and \(2Lm_*'\le10.96(4/27)<m_*(5/4)\). The same completion yields losses at most
\[
 .68(1.248)+.042+1.627(.68)(1.118)+.5(1.248)(.68)+(.43+8.18+2.731^2/4)/4.6<4.85<6.295-.282 .
\]
On \(.288\le p\le1,\ s=1/L\) use \(d=L+1.248-p^2\) and the S98zzzg radical majorants with cuts \([0,.15],[.15,.45],[.45,.8]\). Multiply by \(ps^2(.265p+.0535)(s+.26975)^6(s+.29675)^4\); the degree-\((14,10)\) Bernstein minima exceed \(3.696\cdot10^{-9},1.454\cdot10^{-7},.000799\).

## 5. Exceptional signs

This application requires V201 on the remaining sectors: \(p\le.82,\ L\le5/4\); \(p\le.91,\ L\le-.28\); \(p\le1.015,\ .38\le L\le5/4\); \(p\ge1.15,\ .40\le L\le.50\); and all \(.50\le L\le5/4\). These must use the very same shift, split, taper and .042 charge. No combination of different test fields on disjoint supports is allowed. Conditional on these signs the strict centering margin gives the same contradiction as S98zzzb §5 because \(EL^2>0\) on the nonround positive contact.
