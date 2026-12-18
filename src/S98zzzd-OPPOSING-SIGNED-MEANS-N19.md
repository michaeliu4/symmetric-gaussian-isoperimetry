# S98zzzd. An opposing signed-mean pair and a quintic taper at n=19

**Scope.** No positive T133 paired-hazard contact on the 16/17 tie can have **effective dimension \(n=19\)**. This is not an exclusion for larger ranks, other ties, or arbitrary fixed-dimensional competitors. Use the actual smooth compact convex core with both ordinary and spare-line stability. Notation follows S98zzza–c. The ingredients here are B185, the odd lift R275 (not R278), the exact signed test S98zo/S98zr/S98zzzb, and V192/V193. Scalar endpoints and replays are supplementary to the geometric proof.

## 1. Aperture and frame

Write \(a=1/Eu,\ p=au,\ \epsilon=a^2,\ B=b/a,\ S=E|x-\nu/a|^2,\ l=(1-Eq-ab)/(\epsilon^2 S)\) and
\[
 F=(p-1)/\epsilon,\quad\ell=|x|^2-E|x|^2,\quad L=\epsilon\ell,\quad
 v=EF^2/S,\quad\xi=EF\ell/S .
\]
By B185 here \(d=n-1=18,\ .25083<b<.25342,\ .22876<a,\ .05233<\epsilon<.05892,\ 1.033<B<1.108,\ .0573<ab<.06152\). Also
\[
 S<2.02744,\quad\epsilon S<.12,\quad T<.10513,\quad
 2v\le l\le .792 B^2<.973,\quad p>.3019,
 \qquad S(1.4797+.2108l)<3 .
\]
In fact \(vS<.828\). If \(S\le1.7\) this is immediate, and otherwise
\(l\le .792b^2(18+B-S)<.886\), implying \(vS<1.5(.886)/(1.4797+.2108(.886))\).

Let \(M=Ex\nu^\top/a,\ N=E\nu\nu^\top,\ \Sigma=Exx^\top,\ K=a^{-1}E[(\nu/p)x^\top]\Sigma^{-1}\).
Then \(N\prec.220I\) by B185 and \(N\preceq .73aM,\ EA^2\preceq.73 EA\) by S98zzt. Thus \(\Sigma=I-N+abM\succ .855I\); as before \(\Sigma\preceq1.017I\), and \(M\succeq B(I+2N)/2.076\succ.495(I+2N)\) by B185. Now \(E(p-1)^2=vS\epsilon^2<.003\). The reciprocal argument of S98zzzc §2 gives
\[
 \Gamma\le\frac{b^2T}{(1-.73b)(1-ab)^2}<.00945,\qquad
 E(1/p-1)^2\le\frac{2\Gamma}{4\cdot.997(1-\sqrt{.73b/(2\cdot.997)})^2}<.00981 .
\]
Keep the fourth/eighth moment estimates of S98zzza §3 (only \(b<.254\) needed). V192 applies and we may use
\[
 \|K\|\le2.56,\quad\|K^{-1}\|\le 2.33,\qquad
 |\Pi K^\top\nu|\le1.28,\quad |\Pi K^{-1}\nu|\le 1.301.
\]
For \(H_0=Kx-\nu/(ap)\), use R275 and the position projection as in S98zzza §3. We have \(\lambda_{20}>1+16/30,\ \lambda_1>.81\) in the odd drift spectrum. The high position projection norm is at most \(ab\sqrt S/(16/30+ab)<.148\). Hence
\[
 E|\nabla H_0|^2\ge[1+16/30-(1+16/30-.81)(.148)^2/.855]E|H_0|^2>1.51E|H_0|^2
\]
with the last inequality understood non-strictly if \(H_0\equiv0\).

## 2. Use the common signed moment only once

Put \(r=1+BL/4,\ Z=F-B\ell/4,\ \phi=(r^{-2}-p^{-2})/(2\epsilon),\ \alpha=.85,\ \beta=.17\). As in S98zzzc §3, \(1.94<E\ell^2/S<2.02,\ \xi\ge0\). For each \(f=\phi,\ell\), put \(c_i=E[p^if]/(\epsilon S)\). From (zk.2) the price per unit coefficient before scalar completion, divided by \(2\epsilon^3 S^2\), is at most \(2c_1c_2-c_1^2\). The \(\ell\) price after using **once** the credit \(2\beta B\epsilon S EpL\) from the taper equals at most
\[
 B(1+1.01\epsilon)\xi-\xi^2\le1.175\xi-\xi^2 .
\]
For \(\phi\), one has \(c_2>-.078\) by the square in S98zzzc §3, so if \(c_2\le0\) this price is at most \(.078^2\). Otherwise only \(c_1>0\) needs consideration. Use the signed average identity there:
\[
 \frac{c_1+c_2}{2}=\frac{1}{2S}E\!\left[
 \frac{p-1}{2pr^2}Z^2-\frac B2
  \left(\frac1r+\frac1{2r^2}\right)\ell Z\right].
\]
Now \(p^2\le 1.12+L,\ r>.70,\ (p/r)^2\le 4/(4-1.12)<1.39\) (use \(B\le1.108\) for negative L). Thus
\((p-1)/(2pr^2)<.104,\ (p-r)[1/r+(1+r)/(2r^2)]<.4\).
Expand at \(r=1\) exactly as before, but **keep** the signed contribution of \(\xi\):
\[
 \frac{c_1+c_2}{2}\le
 \frac{.104}{2}\left(.487+\frac{1.108^2\,2.02}{16}\right)
 +\frac{1.108^2}{16}\cdot2.02(1.5+.4)-\frac{3B}{8}\xi
 <.331-.375\xi.
\]
The key is that the radial and reciprocal prices move in opposite directions. Indeed \(2c_1c_2-c_1^2=[(c_1+c_2)^2-(2c_1-c_2)^2]/3\). Hence the combined normalized cost is at most
\[
 .85\max\{.078^2,(\,.331-.375\xi\,)_+^2/.75\}
       +.17(1.175\xi-\xi^2)<.125 .
\]
For the nonconstant branch with \(.375\xi<.331\) both the linear and quadratic coefficients are negative; the constant branch follows by completing a square. Accordingly the total centering charge is \(<2(.12)(.125)E L^2/1.94<.017 E L^2\). No radial credit remains available.

## 3. Global test and central control

Use S98zzzb §§1–2 with the same \(\alpha,\beta,\sigma=.88,\rho=.17\), the new §1 bounds (using 1.51 for the spectral lower bound), and the charge \(.017L^2\) from §2. The new global radial taper is
\[
 \eta=\min(L_+^5,L_+).
\]
It reduces the adverse radial derivative near \(p=r,\ L>0\). No field is switched between regions. The radial integration by parts is unchanged and valid for this Lipschitz taper, including \(L=1\) (use 5 on the left, 1 on the right).

V193 supplies the sign for \(.5\le L\le1\), \(L\le.5,\ p\le .82\), and \(.38\le L\le.5,\ .82\le p\le1.015\). All use the same global coefficients. In the complementary central region \(L\le.5\), use \(U=V=0\) and reproduce the factorization in S98zzzb §3. Write \(\lambda=L_+,\ \Omega=1-\lambda^4\). Then \(C_0,C_1,Y\) are unchanged except for this new \(\Omega\), the current K bound and data. The other coefficients become
\[
 \begin{split}
 G&=.17Bp\Omega(1-B/2)-.017+
 .17p^2[(2/\epsilon-B/p)\lambda^4-2B\epsilon S\lambda^3/p-20\lambda^2D_r],\\
 H&=-.34Bp\Omega/z_1+6.8p^3r^2\lambda^3,
 \end{split}
\]
where \(D_r=\epsilon S+(1-B/2)L-(BL/4)^2,\ z_1=(1+r/p)/(2r^2)\).
In particular the bracket in G is at least
\[
 (35.26-1.108/p_{\min})\lambda^4-(9.7+.266/p_{\min})\lambda^3-2.4\lambda^2 .
\]
This uses \(B>1.03,\ 2/\epsilon>33.94\).

For clarity the rational comparison in the companion file uses interval endpoints as in S98zzzb §3 and the five univariate Bernstein coefficients of this quartic. Allow \(B\in[1.03,1.108]\), \(B(1-B/2)\ge.49416\), \(\epsilon B^2/4=b^2/4<.01606\), and retain \(c\theta^2=(B\theta)^2/(4R)\) exactly in A. For a rectangle use \(j=.25\) when \(p_{\min}\ge1.12\) or when \(L_{\max}\le0,\ D_{\max}<.05\); use \(j=.12\) when \(L_{\max}>0,\ p_{\max}<1.05\); otherwise use \(j=.17\). Use the harmless inverse upper bound 2.331 on this region. Discard rectangles with \(p_{\min}^2>1.12+L_{\max}\); bisect by length in \((L,2p)\) when needed. Since \(p\ge .82\), we have \(L>-.45\) and \(p<1.273\) here. Lower bounds for \(A,g_1,y_1\), and the determinant of S98zzzb §3 are:
\[
\begin{array}{cc|r|rrrr}
L&p&\text{nonempty}&A&g_1&y_1&\text{determinant}\\\hline
[-.45,0]&[.82,1.273]&78&.00097&.0336&6.98&.062\\
[0,.38]&[.82,1.273]&38&.061&.018&1.23&.0169\\
[.38,.5]&[.965,1.273]&68&.0239&.0256&3.75&.0478
\end{array}
\]

## 4. Large radius

For \(L\ge1\) use exactly the cancellation in S98zzzb §4, \(U=V=1,\ j=.4\). Indeed \(t/r^2\le1.39\) gives \(R>0,\ \tau>.2131+.0573/p\). With \(I=1-(p/r)^3,\ J=1-(p/r)^2,\ m=3.522-2.56/(1+.277L)^2\), we have \(0\le P/p^2\le m\) and \(|I|\le1\). The resulting lower bound for \(p^2(E_0-(P+C\sqrt D)^2/4.6)\) is
\[
\begin{aligned}
 &6.42J^2+p^4(4.99L^2-.68D)-.017p^2L^2
 -1.419|I|\sqrt D-.1053 I^2D/(.2131+.0573/p)\\
 &\qquad -[1.228p^4D/(1+L/4)^6+2.549m p^2\sqrt D+p^6m^2]/4.6.
\end{aligned}
\]
The \(4.99\) is \(\le .17(33.94-1.108/.30-.266/.30)\). With \(p\ge1\) one can replace it by 5.53. In this case \(|I|\le.637 L\) by \( (4/2.88)^{3/2}-1<.637\) and concavity of \(1-(1+.277L)^{-3}\). Also \(m/L<1.958,\ (L+1.12)m^2/L^2<8.14\) by \(2Lm'<m(1)\), and \(D\le1.12L\). Dividing by \(p^4L^2\), the total losses are at most
\[
 .68(1.12)+.017+1.419(.637)(1.059)+.495(1.12)(.637)
 +(.361+2.549(1.958)(1.059)+8.14)/4.6<5.09 .
\]
For \(.30\le p\le1\) replace \(|I|\) by 1, J by \(1-p^2/(1+L/4)^2\), D by \(d=L+1.12-p^2\), and \(\sqrt D\) by \((d+c^2)/(2c)\). With \(s=1/L\) choose \(c=3,2,1.5\) on the successive intervals cut by \(0,.15,.45,1\). Multiplication by \(s^2(.2131p+.0573)(s+.25)^6(s+.277)^4\) gives polynomials with degree-\((14,9)\) Bernstein coefficients \(>6.77\cdot10^{-9},\,4.90\cdot10^{-7},\,.00196\), respectively. The replay uses exact rational interpolation.

All possible \((L,p)\) are thereby covered. The actual cost in §2 is strictly smaller than the tested cost since \(E L^2>0\) off the sphere. Integrating the pointwise nonnegative residual contradicts ordinary stability and the frame inequality. This proves exactly the n=19 assertion above.
