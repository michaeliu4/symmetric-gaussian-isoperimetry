# S98zzzf. Delaying the radial taper in the paired moving frame, n=21

**Scope.** Work on a positive T133 maximizing 16/17 contact of effective dimension \(n=21\), ordinary plus spare-line stability, smooth compact convex essential core. The argument below is an exclusion conditional on R279–281, V196 and V197. No scope beyond this contact. Use S98zzzb–e notation throughout, with e denoting the immediately preceding proof only where the label S98zzze appears.

## 1. Aperture, regression and the one centering cost

Write \(d=20,\ a=1/Eu,\ p=au,\ \epsilon=a^2,\ B=b/a,\ S=E|x-\nu/a|^2,\ \ell=|x|^2-E|x|^2,\ L=\epsilon\ell,\ F=(p-1)/\epsilon\),
\(l=\Lambda/(\epsilon^2 S),\ v=EF^2/S,\ \xi=EF\ell/S\).
R279–280 apply before any use of the derivative or integrated selector:
\[
 .25083<b<.25342,\quad .21736<a<.2374,\quad .04724<\epsilon<.05636,\quad
 1.056<B<1.166,\quad \epsilon S<.188,\quad p>.304,\quad
 2v\le l<.792B^2<1.077.
\]
In particular \(\epsilon B>.0545,\ \epsilon B^2/4<.01606\). For \(\Sigma=Exx^\top,\ K=a^{-1}E[(\nu/p)x^\top]\Sigma^{-1},\ H_0=Kx-\nu/(ap)\), V196 with the fourth/eighth/sixteenth coordinate estimates of V194 and the R280 mean and inverse moments, and R281, allow the common bounds
\[
 \|K\|\le2.71,\quad \|K^{-1}\|\le2.33,\quad
 |\Pi K^\top\nu|\le1.39,\quad|\Pi K^{-1}\nu|\le1.25,\qquad
 E|\nabla H_0|^2\ge1.525 E|H_0|^2 .
\]
These numbers need not all be sharp.

We follow S98zzzd §2 to control the cost of **both** centered ordinary Jacobi tests. Take \(r=1+BL/4,\ Z=F-B\ell/4,\ \phi=(r^{-2}-p^{-2})/(2\epsilon)\). By the drift and odd \(px\) trace, \(1.93<E\ell^2/S<2.02,\ \xi\ge0\).
Since \(p^2\le1.188+L,\ r>.653\), we get \((p/r)^2<4/2.812\) by maximizing on the positive and negative L sides (use \(1+1.166 L/4\) for the negative side). Therefore
\[
 \frac{p-1}{2pr^2}<.106,\qquad
 (p-r)\left(\frac1r+\frac{1+r}{2r^2}\right)<.45.
\]
For \(c_i=E(p^i\phi)/(\epsilon S)\), S98zzzc §3 and the signed average in S98zzzd §2 give \(c_2>-.086\) and
\[
 \frac{c_1+c_2}{2}<
 \frac{.106}{2}\left(.539+\frac{1.166^2\cdot2.02}{16}\right)
 +\frac{1.166^2}{16}\cdot 2.02(1.5+.45)-.375\xi<.373-.375\xi .
\]
The **single** \(2\beta B\epsilon S EpL\) credit is used against the radial cost, leaving the combined price divided by \(2\epsilon^3S^2\) bounded by
\[
 .85\max\{.086^2,(\,.373-.375\xi\,)_+^2/.75\}
 +.17(1.233\xi-\xi^2)<.158 .
\]
Indeed \(B(1+1.01\epsilon)<1.233\); on the quadratic branch the linear and quadratic coefficients are negative after adding the two terms. As \(2(.188)(.158)/1.93<.033\), the single total cost is **strictly** less than \(.033 E L^2\).

## 2. Delayed primitive and rectangle-free factorization

Use S98zzzb §§1–2, the shifted integrating factor \(\theta=2(\sigma-r^{-2})/B\), and the unshifted \(\phi\) above. The entire surface uses the following constant data and one Lipschitz taper:
\[
 (\alpha,\beta,\rho,\sigma)=(.85,.17,.17,.90),\qquad
 h_5=(8/9)^4,\qquad \eta=\min(h_5L_+^5,L_+).
\]
The switch is now \(L=9/8\). This delays the radial derivative cost near the moderate-displacement axis while preserving the exact cancellation of the singular normal columns on the far tail. The integration by parts for \((L-\eta)X\) is unchanged; at the switch either derivative bound holds on the level set since \(\nabla L=0\) almost everywhere there.

For \(L\le.5\), set \(\lambda=L_+\), \(\Omega=1-h_5\lambda^4\), \(D_r=\epsilon S+(1-B/2)L-B^2L^2/16\). With \(U=V=0\), S98zzzb §3, S98zzzd §3 give \(C=C_0L+C_1z\) and, after charging \(.033 L^2\), \(E_0=GL^2+HLz+Yz^2\). In those formulas use the §1 bounds, \(\sigma=.90\), and
\[
\begin{aligned}
 C_0&=.68\Omega r^3-.225 B^2(1+r+r^2),\\
 G&=.17Bp\Omega(1-B/2)-.033+
 .17p^2 h_5[(2/\epsilon-B/p)\lambda^4-2B\epsilon S\lambda^3/p-20\lambda^2 D_r],\\
 H&=-.34Bp\Omega/z_1+6.8 h_5p^3r^2\lambda^3,
 \qquad z_1=(1+r/p)/(2r^2).
\end{aligned}
\]
The signed test at \((L,z)=(0,0)\) is included; no division by a pointwise defect is used.

## 3. Central signs

As in S98zzze §4 keep a pressure pair \(B\le B_*,\ 1+\epsilon S\le t_*\). On the consecutive bands with endpoints \(1.056,1.078,1.102,1.132,1.166\), take
\[
 (B_*,t_*)=(1.078,1.188),\ (1.102,1.165),\
 (1.132,1.116),\ (1.166,1.061)
\]
respectively, by the monotonicity of \((20+B)b^2/B^2\). Use \(2/\epsilon>35.48,\ B(1-B/2)\ge.48622\). The bracket in G is bounded below by
\[
 (36.87-B_*/p_{\min})\lambda^4-
 [9.44+2B_*(t_*-1)/p_{\min}]\lambda^3-20(t_*-1)\lambda^2 .
\]
Here \(35.48+5(1.056)^2/4>36.87\). Keep the same pointwise j choices as S98zzze, including the overrides, with
\[
 c=\frac{B^2}{4(\rho-jp^4D/r^6)},\qquad
 d_0\le \frac{.01606}{.26575+.0545/p-.01606/j},\qquad
 D=1+\epsilon S+L-p^2 .
\]
Keep \(c\theta^2=(B\theta)^2/(4R)\). The clearance check is precisely S98zzzb §3's \(A,g_1,y_1,4g_1y_1-(|H|+2X_0|C_0 C_1|)^2\) using the five Bernstein coefficients of this one quartic as in S98zzzd.

The supplementary rational check has \(p_{\max}=1.30\) from the D bound, with the following numbers of nonempty rectangles in pressure order:
\[
\begin{array}{c|c|rrrr}
 L &p_{\min}&&&&\\\hline
 [-.36,-.28]&.91&17&7&1&0\\
 [-.28,0]&.82&27&26&17&12\\
 [0,.38]&.82&139&120&50&44\\
 [.38,.50]&1.015&102&78&40&21
\end{array}
\]
For the first row \(p\ge.91\) already implies \(L\ge.91^2-1.188>-.36\). All four clearances exceed \(.0054,.0077,1.24,.0000664\) respectively. The four numerical pressure bands only simplify the endpoint comparison.

## 4. Delayed tail

On \(L\ge9/8,\ U=V=1,\ \eta=L\), put \(I=1-(p/r)^3,\ J=1-(p/r)^2\). Use \(j=.4\) on \(p\ge1\) and .54 on \(p\le1\). Indeed \(p^4D/r^6\le4[(L+1.188)/(1+.264L)^2]^3/27<.390\) since \(B\ge1.056,\ (L+1.188)/(1+.264L)^2\le1/[4(.264)(1-.264\cdot1.188)]\); if \(p\le1\), maximize up to 1 before decreasing to get \(p^4 D/r^6\le(L+.188)/(1+L/4)^6<.297\). Hence \(R>0\) and \(\tau\ge\tau_0+.0545/p\), with \(\tau_0=.2256,.236\), respectively. For the normal columns
\[
 0\le 2(1.39)(.90-r^{-2})+1.25B(.90)\le m=3.814-\frac{2.78}{(1+.2915L)^2}.
\]
Use the S98zzzb §4 cancellation \(I/2-.85 I^2/4-(1+.15I)^2/4.6=-(1-I)^2/4.6\), unchanged by the shift in \(\sigma\). Then \(p^2(E_0-(P+C\sqrt D)^2/4.6)\) is bounded below by
\[
\begin{aligned}
 &(7.539-.248/p)J^2+p^4[(6.031-.265/p)L^2-.68D]-.033p^2L^2\\
 &\quad -1.621|I|\sqrt D-.118 I^2 D/(\tau_0+.0545/p)\\
 &\quad -[1.360\,p^4D/(1+L/4)^6+2.682m p^2\sqrt D+p^6m^2]/4.6 .
\end{aligned}
\]
In particular the \(1/p\) radial loss is at most \(.17(1.166)+.34(1.166)(.188)/(9/8)<.265\).

For \(p\ge1\), use \(|I|\le1,\ |I|\le.669 L\): the negative part is bounded by \((4/2.812)^{3/2}-1<.697\), the positive by \(1-(1+.2915L)^{-3}\). The S98zzze square gives
\(p^2m^2+2.682m\sqrt D/p^2\le(L+1.188)m^2+2.682^2/4\).
Also \((L+1.188)m^2/L^2<9.15\), decreasing by \(2Lm'\le11.12(4/27)<m(9/8)\). Thus after dividing by \(p^4L^2\) the total losses beyond .265 are at most
\[
 .68(1.188)+.033+1.621(.669)(1.09)+.524(1.188)(.669)
 +(.424+9.15+2.682^2/4)/4.6<4.92<6.031-.265 .
\]

For \(.30\le p\le1\), repeat S98zzze's radical majorants with \(s=1/L\) on \([0,.15],[.15,.45],[.45,8/9]\), \(d=L+1.188-p^2\) and majorants \(\sqrt D\le(d+C_*^2)/(2C_*)\) for \(C_*=3,2,1.5\), respectively. Use \(|I|\le1,\ J\ge1-p^2/(1+L/4)^2\ge0\). Multiply by \(p s^2(.236p+.0545)(s+.25)^6(s+.2915)^4\) as in S98zzzd §4; the degree-\((14,10)\) Bernstein minima exceed \(2.56\cdot10^{-9},9.47\cdot10^{-8},.000588\) by exact interpolation.

## 5. Exceptional-support interface

The remaining signs are \(p\le.82,\ L\le.5\), also \(p\le.91,\ L\le-.28\), \(p\le1.015,\ .38\le L\le.5\), and all \(.5\le L\le9/8\), intersected with the physical constraints. V197 supplies all these signs with the **same** global field, shift, taper and .033 charge. Its slightly tighter operator bounds from V196, and coupling of the two directions of the polar metric, concern only the pointwise comparison. S98zzzb §5 now gives the contradiction because of the strict centering margin and \(EL^2>0\) on a nonspherical compact contact. This last interface and the assumptions of §1 are explicit dependencies; the central and tail proof does not substitute for them.
