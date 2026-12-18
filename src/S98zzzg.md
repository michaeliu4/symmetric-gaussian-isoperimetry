# S98zzzg. Moving energy from the odd spectral gap into the inverse frame, n=22

**Scope.** A positive T133 maximizing paired-hazard contact on the 16/17 tie cannot have effective dimension \(n=22\), under the standing compact smooth convex core hypotheses, ordinary and spare-line stability. No other pressure or rank is asserted. Use S98zzzb–f notation and the analytic inputs of R279–282, V198–199. The new ingredient is a global spectral split *depending on position*: its derivative term is favorable where a constant split gives too little room to complete the angular squares.

## 1. Pressure, width, and the two frame columns

Here \(d=21,\ a=1/Eu,\ p=au,\ \epsilon=a^2,\ B=b/a,\ S=E|x-\nu/a|^2=21+B-1/\epsilon,\ D_*=\epsilon S\).
Write \(\ell=|x|^2-E|x|^2,\ L=\epsilon\ell,\ D=1+D_*+L-p^2,\ F=(p-1)/\epsilon,\ \Lambda=1-Eq-ab,\ l=\Lambda/(\epsilon^2 S),\ v=EF^2/S,\ \xi=EF\ell/S\). Keep R280's \(\Gamma\) and \(T\), and \(N=E\nu\nu^\top,\ M=Ex\nu^\top/a,\ \Sigma=Exx^\top\).

As in R280 and S98zzze, \(.25083<b<.25342,\ a<x_{\rm ref}<.25,\ 0<S<6,\ 21a^2+ba\ge1\), so \(a>.21226\). By R192 and R266, \(2v\le l\le.792 B^2\). We claim \(a<.2347\). Suppose otherwise. Then \(B<1.08,\ aR_*(1+aR_*-ab)>1.764\), where \(R_*=1/x_{\rm ref}>4\). By (280.2) with \(D_*=\epsilon S<6/16=.375\) one has \(\Lambda<\max(.02205\cdot.375,.35(.25-.2347))\), hence \(g=3-Eq<2.072\).
Again \(C=EA+aN\) satisfies
\[
 C/a\succeq B\left[1/g+(2/g-1+1/B)(.25083/g)^2/1.017\right]I.
\]
Use the dimension-aware S98zzze §1 bound with \(d=21\) and the improved two-sample constant .328 of R280 §2. For \(S\le s_*,\ \epsilon\le e_*,\ a\le a_*,\ C/a\succeq cI\), the same Cayley matrix \(Y_C\) and \(W=W(1)\) give
\[
 \frac{E|Y_C-EY_C|^2}{\epsilon^2 S}
 \le\frac{2(1.08)+e_*+[42e_*+4+2e_*(1+s_*)]l}{2-(1.08+2s_*)e_*}
 <u_0+v_0l,\qquad
 \frac{W}{a^3 S}\ge
 \frac{c(1-e_*l)-.328e_*(u_0+v_0l)}{1+c a_*}>w-zl .
\]
Use the following successive bounds, with \(B>.25083/a_*\) in the lower estimate for C:
\[
\begin{array}{rrrr|rrr|rr}
s_*&e_*&a_*&g_{\max}&c&u_0&v_0&w&z\\\hline
6&.0625&.25&2.072&.497&1.880&6.343&.407&.144\\
4.25&.0557&.236&2.068&.527&1.512&4.73&.444&.104
\end{array}
\]
Indeed T134/B119 with \(.597<\omega<.76\) gives
\[
 \frac{6-S}{S}>\frac{1.764}{b+\omega}[al+\omega(w-zl)]
 >\frac{1.764\cdot.597 w}{.851}.
\]
The first row gives \(S<4\), hence \(a<.236\) by monotonicity of \(21+b/a-a^{-2}\) in a. Now (280.2) gives \(\Lambda<\max(.02205\cdot4\cdot.0557,.005355)\) and \(g<2.068\). The second row gives \(S<3.873\), whereas at \(a=.2347,\ b=.25083\) the expression for S exceeds 3.914. This contradiction proves the claim.

Consequently
\[
 .04505<\epsilon<.05509,\quad 1.068<B<1.194,\quad S<3.926,\quad
 D_*<.2163,\quad ab>.0532,\quad b^2/4<.01606 .
\]
Apply (280.2) with split \(a_0=.22842\). Below it \(\Lambda<.04917(21a_0^2+.25342a_0-1)<.007552\), and the same upper holds after dividing by \(a^4,a_0^4\) respectively, by monotonicity of \((21a^2+.25342a-1)/a^4\). Above it \(\Lambda<\max(.02205\cdot.2163,.350(.25-a_0))=.007553\). Hence \(v S\le\Lambda/(2a^4)<1.39\).
For \(a\le.23\) apply (280.1)'s first bound at the upper endpoints to obtain \(\Gamma<.0116\). For the rest use .62 of that bound and .38 of the second, discard the negative coefficient of \(\Lambda\), and test the convex quadratic at .23 and .2347 to get \(\Gamma<.0118\). Since \(E(p-1)^2\le\Lambda/2<.004\), R280's reciprocal argument gives
\[
 \max\{E(1/p-1)^2,E|\nabla(1/p)|^2\}
 \le\frac{2\Gamma}{4\cdot.996(1-\sqrt{.73b/(2\cdot.996)})^2}<.0124 .
\]
By R279 \(u>1.375,\ p>.291,\ N\prec.247I\); by S98zzt \(N\preceq .73a M\), so \(.837 I\prec\Sigma\preceq1.017 I\). By R27 \(M\succeq B(I+2N)/g\succ .517(I+2N)\) since \(B>.25083/.2347,\ g<2+.25342(.2347)+.00756\). This verifies the moment inputs of V198. For \(K=a^{-1}E[(\nu/p)x^\top]\Sigma^{-1},\ H_0=Kx-\nu/(ap)\), V198 yields
\[
 \|K\|\le2.68,\quad\|K^{-1}\|\le2.33,\quad
 |\Pi K^\top\nu|\le1.41,\quad|\Pi K^{-1}\nu|\le1.31
\]
and the mixed normal-column gain in its §3.

## 2. Variable spectral split

Let \(P_-\) project onto the lowest 22 odd drift modes. By R282, \(\lambda_{23}>\lambda=1.546,\ \lambda_1>\beta_0=.86\). By (281.2–3) and \(EH_0 x^\top=0\) the low fraction of \(H_0\) is at most
\[
 q_0=\frac{b^2[\Gamma+.14^2\|aM\|/(4b)]}{(\lambda-1)^2(\lambda-.86)\cdot.837}<.00784 ,
\]
using \(\|aM\|<.465\) from R276's envelope at .247. For \(x_0=L_-=\max(-L,0),\ G_0=.19x_0^2,\ m=\sqrt{.83}(1-G_0)\), one has \(L>-1.133\) by the p floor, so \(G_0<.244\). Keep \(1-m^2\) of the gradient energy for the inverse-frame square, and integrate the remaining part:
\[
 E m^2|\nabla H_0|^2
 =E|\nabla(mH_0)|^2+E m\mathscr Dm\, |H_0|^2,\qquad
 \|P_-mH_0\|_2^2\le .83[(7/3)q_0\|H_0\|_2^2+1.75E G_0^2|H_0|^2].
\]
The second estimate is Young applied to \(P_-H_0-P_-(G_0 H_0)\). The first is valid across \(L=0\) since \(m'\) is continuous. Use \(\mathscr D L=-2L+2B\epsilon(p-1),\ |\nabla L|^2=4\epsilon D\) to compute for \(L<0\)
\[
 m\mathscr D m=.83(1-G_0)[4G_0+.76 B\epsilon x_0(p-1)-1.52\epsilon D].
\]
Thus the integrated coefficient of \(|H_0|^2\) is bounded below by .83 times
\[
 \lambda-(7/3)(\lambda-\beta_0)q_0
 +(4-2\lambda)G_0-[4-\lambda+1.75(\lambda-\beta_0)]G_0^2
 -(1-G_0)[.76\epsilon Bx_0(1-p)_++1.52\epsilon D]\mathbf1_{L<0}.
\]
Here the constant is \(>1.533\), the two G terms are nonnegative in sum by \(.908-3.6545(.244)>0\), and the last loss **after multiplication by .83** is at most \(.070(1.217-p^2)\mathbf1_{L<0}\), using \(D\le1.217-p^2-x_0\) there. Meanwhile \(1-m^2\ge.17+.276L_-^2\). This gives precisely the following usable bounds in S98zzzb §2 after the local Young cost with parameter j:
\[
 R\ge.17+.276L_-^2-jp^4D/r^6,\qquad
 \tau\ge .26575+.0532/p-.01606/j-.070(1.217-p^2)\mathbf1_{L<0}.
\]
Indeed \(.83(1.525)-1=.26575\); these weakened constants leave slack. No separate use of a constant gradient split is made.

## 3. One centering charge

Write \(r=1+BL/4,\ Z=F-B\ell/4,\ \phi=(r^{-2}-p^{-2})/(2\epsilon)\). As in S98zzzc §3, \(2v\le l\le.792 B^2<1.13,\ \xi\ge0,\ 1.93<E\ell^2/S<2.02\). From \(p^2\le1.217+L\),
\((p/r)^2\le4/(4-1.217)<1.438\) (on \(L<0\) bound at zero using \(r\ge1+1.194L/4\)). Therefore
\((p-1)/(2pr^2)\le(2/27)1.438<.107\).
For \(p>r\), \(0<D_*+(1-B/2)L-B^2 L^2/16\), forcing \(L>-.60,\ r>.8209\), and
\[
 (p-r)[1/r+(1+r)/(2r^2)]<.424 .
\]
The signed average formula of S98zzzc–d with \(c_i=E(p^i\phi)/(\epsilon S)\) gives \(c_2>-.090\) and
\[
 \frac{c_1+c_2}{2}<
 \frac{.107}{2}\left(.565+\frac{1.194^2\cdot2.02}{16}\right)
 +\frac{1.194^2}{16}\cdot2.02(1.5+.424)-.375\xi<.387-.375\xi .
\]
Use \((\alpha,\beta)=(.85,.17)\). As in S98zzzf, apply the single \(2\beta B\epsilon S EpL\) credit exactly once. The combined normalized price is bounded by
\[
 .85\max\{.090^2,(\,.387-.375\xi\,)_+^2/.75\}
 +.17(1.261\xi-\xi^2)<.170 ,
\]
since \(B(1+1.01\epsilon)<1.261\) and the variable branch is decreasing. Thus the total price is strictly less than \(.039 EL^2\) by \(2(.217)(.170)/1.93<.039\).

## 4. The delayed taper and the central quadratic form

Use globally the same S98zzzf shift \(\sigma=.90,\ \theta=2(\sigma-r^{-2})/B\), unshifted \(\phi\), \(h_5=(6/7)^4,\ \eta=\min(h_5 L_+^5,L_+)\). The switch is \(7/6\). The ordinary and radial tests of S98zzzb remain the same: only the division of the inverse-frame energy in §2 varies with position.

For \(L\le.50,\ U=V=0\) repeat S98zzzf §§2–3, with the new \(h_5\), replacing .033 by .039. In particular for \(\lambda_+=L_+,\ \Omega=1-h_5\lambda_+^4,\ D_r=D_*+(1-B/2)L-B^2L^2/16\),
\[
\begin{aligned}
 C_0&=.68\Omega r^3-.225 B^2(1+r+r^2),\\
 G&=.17Bp\Omega(1-B/2)-.039+
 .17p^2 h_5[(2/\epsilon-B/p)\lambda_+^4-2B D_*\lambda_+^3/p-20\lambda_+^2 D_r],\\
 H&=-.34Bp\Omega/z_1+6.8h_5p^3r^2\lambda_+^3,\quad z_1=(1+r/p)/(2r^2),\quad z=z_1(p-r).
\end{aligned}
\]
As in S98zzzf §3 keep \(B\in[B_0,B_1],\ 1+D_*\le t_*\), now with the following rows by monotonicity of \((21+B)b^2/B^2\):
\[
 (1.068,1.081,1.217),\quad(1.081,1.097,1.214),\quad
 (1.097,1.125,1.181),\quad(1.125,1.16,1.123),\quad(1.16,1.194,1.06).
\]
Use \(B(1-B/2)>.48118,\ 2/\epsilon>36.30\). Bound the bracket in G from below by
\[
 (37.73-B_1/p_{\min})\lambda_+^4-
 [9.32+2B_1(t_*-1)/p_{\min}]\lambda_+^3-20(t_*-1)\lambda_+^2
\]
as \(2/.05509+20(1.068)^2/16>37.73\). Take j as in S98zzze, with §2's new R and \(\tau\). These are positive on the accepted rectangles. The coefficient comparison is the same four signs of S98zzzf, keeping \(c\theta^2=(B\theta)^2/(4R)\), and using both \(B_0,B_1\) in \(C_0,C_1,H\). There is one useful alternative in the sector \(0\le L\le L_1,\ L_1>0,\ p_{\max}<r_{\min}\): with \(d_z=(z_1)_{\min}(r_{\min}-p_{\max})/L_1\) one has \(|z|\ge d_z L\). Thus instead of the determinant it suffices that
\[
 y_1>0,\qquad f_r=y_1-(|H|+2X_0|C_0 C_1|)/d_z+\min(g_1,0)/d_z^2>0 .
\]
Here \(X_0=D/(4A)\) in the Schur bound. In this case the four recorded signs are \(A,f_r,y_1,f_r\).

The supplementary rational replay has the following nonempty rectangle counts in ascending pressure-ratio order. A dash in the upper p bound means 1.311, a consequence of \(D\ge0,\ L\le.50\).
\[
\begin{array}{c|cc|rrrrr}
 L &p_{\min}&p_{\max}&&&&&\\\hline
 [-.39,-.28]&.91&-&58&90&13&1&0\\
 [-.28,0]&.82&-&47&54&40&25&20\\
 [0,.38]&.82&-&65&69&67&43&33\\
 [.38,.40]&1.015&-&13&9&8&5&3\\
 [.40,.50]&1.015&1.15&38&44&30&15&12
\end{array}
\]
The first row suffices since \(p\ge.91\) implies \(L\ge.91^2-1.217>-.39\). All four signs, with the indicated alternative, exceed \(.00178,.00302,.4188,.002071\). The signed comparison at \(L=z=0\) uses the undivided quadratic form.

## 5. The far tail and seams

On \(L\ge7/6\), take \(U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\). The tail uses the constant part of the split only. For \(p\ge1\), \(j=.4\) is allowed since
\[
 p^4 D/r^6\le(4/27)\left[\frac1{4(.267)(1-.267\cdot1.217)}\right]^3<.396 .
\]
For \(p\le1\), use \(j=.54\) since \(p^4 D/r^6\le(L+.217)/(1+.267L)^6<.272\), decreasing on this range. Hence \(R>0,\ \tau\ge\tau_0+.0532/p\) with \(\tau_0=.2256,.236\) respectively. For the normal columns use
\[
 0\le 2(1.41)(.90-r^{-2})+1.31B(.90)
 \le m_*=3.946-\frac{2.82}{(1+.2985L)^2}.
\]
The exact S98zzzb §4 cancellation then gives as a lower bound for \(p^2(E_0-(P+C\sqrt D)^2/4.6)\)
\[
\begin{aligned}
 &(7.713-.254/p)J^2+p^4[(6.171-.279/p)L^2-.68D]-.039p^2L^2\\
 &\quad-1.684|I|\sqrt D-.116 I^2D/(\tau_0+.0532/p)\\
 &\quad-[1.426p^4D/(1+.267L)^6+2.747m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
For \(p\ge1\), \(|I|\le1,\ |I|\le.67L\): bound the negative part by \(1.438^{3/2}-1<.725\), the positive by \(1-(1+.2985L)^{-3}\). Also \((L+1.217)m_*^2/L^2<10.05\) by the endpoint and \(2Lm_*'\le11.28(4/27)<m_*(7/6)\). By the same completion as S98zzzf §4, after dividing by \(p^4L^2\) the losses beyond .279 are bounded by
\[
 .68(1.217)+.039+1.684(.67)(1.104)+.515(1.217)(.67)
 +(.43+10.05+2.747^2/4)/4.6<5.23<6.171-.279.
\]
For \(.29\le p\le1,\ s=1/L\), use \(d=L+1.217-p^2,\ \sqrt D\le(d+C_*^2)/(2C_*)\) for \(C_*=3,2,1.5\) respectively on \([0,.15],[.15,.45],[.45,6/7]\), with \(|I|\le1,\ J\ge1-p^2/(1+.267L)^2\). Multiply by \(ps^2(.236p+.0532)(s+.267)^6(s+.2985)^4\). Exact degree-\((14,10)\) Bernstein minima exceed \(3.405\cdot10^{-9},8.089\cdot10^{-8},.000667\).

Finally V199 covers \(p\le.82,\ L\le7/6\); \(p\le.91,\ L\le-.28\); \(p\le1.015,\ .38\le L\le7/6\); \(p\ge1.15,\ .40\le L\le.50\); and all \(.50\le L\le7/6\). It uses precisely the spectral coefficients of §2 and the same field, shift, delayed taper and .039 charge. Only the local square completions vary. The right and left taper inequalities meet at \(7/6\), with no level-set issue since \(\nabla L=0\) almost everywhere on such a level set. The S98zzzb §5 contradiction follows from the strict centering reserve and \(EL^2>0\) on the nonspherical compact contact.
