# S98zzzi. Shifted covariance and spectral-frame test at effective n=24

**Scope.** Positive T133 maximizing contact at the 16/17 paired hazard, effective \(n=24\), with the same smooth compact convex core, ordinary and spare-line stability as S98zzzg. This excludes just this rank using R283, R285 and V202–203. The new aperture is the translated Cayley test of R285; V202 controls the angle between the dual moving columns by their numerical range.

## 1. Geometry, fields and signed means

Use S98zzzh except that \(d=23,\ S=23+B-a^{-2},\ D_*=\epsilon S,\ D=1+D_*+L-p^2\). From R285 and V202, simultaneously,
\[
\begin{gathered}
 .25083<b<.25342,\quad .20984<a<.2264,\quad .04403<\epsilon=a^2<.05128,
 \quad 1.107<B=b/a<1.208,\quad D_*<.237,\quad p>.279,\\
 \|K\|\le2.91,\quad \|K^{-1}\|\le2.33,\quad
 |\Pi K^\top\nu|\le1.45,\quad |\Pi K^{-1}\nu|\le1.165 .
\end{gathered}
\]
In particular \(\epsilon B=ab>.0526,\ \epsilon B^2/4<.01606\). From R192 and R266,
\(2v\le l<.792 B^2,\ v<.578,\ 1.93<E\ell^2/S<2.02,\ \xi=EF\ell/S\ge0\), the last two as in S98zzzc §3. Use
\[
 (\alpha,\beta,\sigma)=(.85,.17,.90),\quad r=1+BL/4,\quad
 \theta=2(\sigma-r^{-2})/B,\quad
 h_5=(4/5)^4,\quad \eta=\min(h_5 L_+^5,L_+).
\]

Take \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), \(c_i=E(p^i\phi)/(\epsilon S)\). On \(L\ge0\),
\[
 p^2/r^2\le\frac1{1.107(1-1.107\cdot1.237/4)}<1.374 ,
\]
and on the other side the ratio is at most \(1.237\) using \(r\ge1+1.208L/4\). Thus
\((p-1)/(2pr^2)<.102\) by the same two-sign comparison as S98zzzc–h. Also
\[
 (p-r)[1/r+(1+r)/(2r^2)]=(p/r-1)(1.5+.5/r)<.345:
\]
for positive \(L\) use \(r\ge1\); for negative \(L\), \(r>.64,\ p/r\le\sqrt{1.237}\). As before \(c_2>-.093\) and
\[
 \tfrac12(c_1+c_2)
 <\tfrac{.102}2(.578+1.208^2\cdot2.02/16)
    +(1.5+.345)1.208^2\cdot2.02/16-.375\xi <.379-.375\xi.
\]
After using the \(2\beta B\epsilon S EpL\) radial credit just once, the combined normalized cost is bounded by
\[
 .85\max\{.093^2,(\,.379-.375\xi\,)_+^2/.75\}+.17(1.271\xi-\xi^2)<.163.
\]
Indeed \(B(1+1.01\epsilon)<1.271\), and on the positive-part branch the two nonconstant coefficients are negative. We charge \(.041 EL^2\) globally, strictly above cost since \(2(.237)(.163)/1.93<.0401\).

## 2. Spectral discount

Use exactly S98zzzh §2 at d=23 with R283's \(\lambda=1.57,\ \beta_0=.849\), so the low projection loss satisfies \((\lambda-\beta_0)q_0<.00653\). Take \(x_0=L_-<1.16\), \(G_0=.30x_0^2,\ m=\sqrt{.83}(1-G_0)\). Use the same Young coefficients \(3,1.5\): \(\lambda-3(.00653)>1.55\) and
\[
 .83[(4-2\lambda)G_0-(4-\lambda+1.5(\lambda-\beta_0))G_0^2]
 \ge .214 x_0^2-.263 x_0^4 .
\]
On \(L<0\) use \(D\le1.237-p^2-x_0\). The remaining derivative cost is bounded below by
\[
 -.103(1.237-p^2)+.049 x_0
\]
because \(2.4(.83)(.05128)<.103\) and
\(.83(.04403)[2.4-1.20(1.208)(.721)]>.049\). This lower bound is nonpositive, so dropping the factor \(1-G_0\) here is valid. Use
\[
 \begin{aligned}
 R&=.17+.498x_0^2-.0747x_0^4-jp^4D/r^6,\\
 \tau&=.2865+.0526/p-.01606/j
 -.103(1.237-p^2)\mathbf1_{L<0}
 +.049x_0+.214x_0^2-.263x_0^4 .
 \end{aligned}
\]
These are the two coefficients inside the integrated comparison, not a separate pointwise spectral assumption.

## 3. Central signs

Take the quadratic form in S98zzzg §4 with \(U=V=0\), \(h_5\) as above and .041 centering debit. Use \(2/\epsilon>39.00,\ B(1-B/2)>.47836\). The bracket in G, with \(\lambda_+=L_+\), is bounded below by
\[
 (40.533-B_1/p_{\min})\lambda_+^4
 -[8.93+2B_1(t_*-1)/p_{\min}]\lambda_+^3
 -20(t_*-1)\lambda_+^2
\]
since \(2/.05128+20(1.107)^2/16>40.533\). In the pressure comparison \(B_0\le B\le B_1,\ 1+D_*\le t_*\) use the consecutive endpoints
\[
 (1.107,1.114,1.12,1.126,1.13,1.14,1.15,1.16,1.17,1.18,1.20,1.208)
\]
and bounds
\[
 (1.237,1.237,1.235,1.223,1.214,1.193,1.173,1.154,1.134,1.116,1.08)
\]
by monotonicity of \((23+B)b^2/B^2\). Use the pointwise j choices and the optional sector \(p_{\max}<r_{\min}\) of S98zzzg. On a negative-L rectangle the uncharged part of R is increasing in \(x_0\); use separate extrema in \(\tau\). Both denominators are positive on the accepted boxes.

Here are the counts of nonempty rectangles in the rational replay. A dash means \(p\le1.318\), automatic at \(L\le.5\).
\[
\begin{array}{c|cc|rrrrrrrrrrr}
 L &p_{\min}&p_{\max}&&&&&&&&&&&\\\hline
 [-.41,-.28]&.91&-&99&135&157&54&39&15&6&3&1&1&0\\
 [-.28,0]&.82&-&61&73&76&63&62&52&44&41&35&36&26\\
 [0,.38]&.82&-&55&62&69&58&64&51&44&42&38&41&30\\
 [.38,.40]&1.015&-&7&7&7&7&7&7&7&7&4&4&3\\
 [.40,.50]&1.015&1.15&24&25&30&23&25&21&16&13&12&13&10
\end{array}
\]
The first row suffices since \(p\ge.91\) implies \(L\ge.91^2-1.237>-.41\). The four recorded signs as in S98zzzg exceed \(.000455,.001813,.3778,.000102\), respectively.

## 4. Delayed tail

Take \(L\ge5/4,\ U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\).
Use \(j=.4\) for \(p\ge1\), .54 for \(p\le1\). Indeed
\[
 p^4D/r^6\le(4/27)[1/(1.107(1-1.107\cdot1.237/4))]^3<.384
\]
and \(p\le1\) gives at most \((L+.237)/(1+.27675L)^6<.251\). Thus \(\tau\ge\tau_0+.0526/p\), with \(\tau_0=.246,.256\), respectively. Use
\[
 0\le2(1.45)(.90-r^{-2})+1.165B(.90)\le m_*=3.877-2.90/(1+.302 L)^2 .
\]
Using S98zzzg §5 with these constants gives as lower bound after the same \(p^2\) multiplication
\[
\begin{aligned}
 &(8.287-.257/p)J^2+p^4[(6.63-.284/p)L^2-.68D]-.041p^2L^2\\
 &\quad-1.752|I|\sqrt D-.136 I^2D/(\tau_0+.0526/p)\\
 &\quad-[1.460p^4D/(1+.27675L)^6+2.779m_*p^2\sqrt D+p^6m_*^2]/4.6.
\end{aligned}
\]
Here \(.17(1.208)+.34(1.208)(.237)/(5/4)<.284\). For \(p\ge1\), \(|I|\le1,\ |I|\le.68L\) and \((L+1.237)m_*^2/L^2<8.79\) by its value at \(5/4\) and \(2Lm_*'\le11.60(4/27)<m_*(5/4)\). The same completion yields losses at most
\[
 .68(1.237)+.041+1.752(.68)(1.113)+.554(1.237)(.68)+(.43+8.79+2.779^2/4)/4.6<5.11<6.63-.284 .
\]
On \(.279\le p\le1,\ s=1/L\) use \(d=L+1.237-p^2\) and the S98zzzg radical majorants with cuts \([0,.15],[.15,.45],[.45,.8]\). Multiply by \(ps^2(.256p+.0526)(s+.27675)^6(s+.302)^4\); the degree-\((14,10)\) Bernstein minima exceed \(3.984\cdot10^{-9},9.661\cdot10^{-8},.000824\).

## 5. Seams

V203 covers the remaining sectors: \(p\le.82,\ L\le5/4\); \(p\le.91,\ L\le-.28\); \(p\le1.015,\ .38\le L\le5/4\); \(p\ge1.15,\ .40\le L\le.50\); and all \(.50\le L\le5/4\). It uses exactly the same shift, split, taper and .041 charge. Only the local square completions vary. Combining the signs gives the S98zzzb §5 contradiction, since \(EL^2>0\) on the nonround positive contact and the centering margin is strict.
