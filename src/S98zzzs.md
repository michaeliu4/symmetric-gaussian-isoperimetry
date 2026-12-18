# S98zzzs. The second common moving frame and the sign of its normal residual

**Scope.** At a positive T133 strict contact on the 15/16 chord with smooth compact convex core and ordinary and spare-line stability, take \(21\le n=d+1\le25\). Assume R296–297, V220, and the frame bounds in §1. We establish one comparison simultaneously on the central and far-radius sectors. This is not on its own an exclusion: the exceptional sectors in §5 must still be supplied.

## 1. Lower and upper inputs

Keep S98zzzq notation. R296–297 and V220, using \(L_{\rm dil}\le1.225T\), give
\[
 .2591<b<.26195,\quad .2056<a<.2386,\quad 1.085<B<1.28,\quad
 \epsilon<.057,\quad p>.270,\quad D_*<.284,\quad
 ab>.0524,\quad b^2/4<.01716.
\]
For one unified envelope use
\[
 1+D_*\ \le\ \min\{1.284,\ 1.202+1.62(B-1.085),\ (24+B)(.26195/B)^2\}. \tag{S.1}
\]
Indeed at each upper \(a=A_n\) in R296, inserting \(B=.2591/A_n\) in the middle term already exceeds the corresponding \(1+D_*\) cap by more than .00041. There are no dimension-dependent frame parameters.

The required matrix estimates (V221) are
\[
 \|K\|\le3.06,\quad\|K^{-1}\|\le2.56,\quad
 \|\Pi K^\top\nu\|\le1.62,\quad\|\Pi K^{-1}\nu\|\le1.28,\quad
 2\langle \Pi K^\top\nu,\Pi K^{-1}\nu\rangle\le.60 .
\]
Use S98zzzq with \((\alpha,\beta,\sigma)=(.85,.19,.90)\) and the same taper \(\eta=\min((5/6)^4 L_+^5,L_+)\). S98zzzr still gives a combined charge \(<.039 EL^2\) because \(\Lambda<.423(.2581-a)\) and the only place \(\beta\) enters that proof is through \(\beta/B^2\le.19/1.085^2<.17\) in (P.5). Spend the radial credit exactly once there.

## 2. Common spectral weights

By R297 and T212 the spectral inputs in S98zzzq §§1–2 can be taken as
\[
 \lambda=1.634,\quad \beta_0=.84,\quad
 \lambda-3(\lambda-\beta_0)q_0>1.615.
\]
Use \(G_0=.30x^2,\ x=L_-,\ m=\sqrt{.83}(1-G_0)\) globally. The same split yields
\[
 \begin{aligned}
 R&=.17+.498x^2-.0747x^4-jp^4D/r^6,\\
 \tau&=.34045+.0524/p-.01716/j+
 .83\big\{(1-G_0)[2xG_0'-\epsilon(2BG_0'(1-p)_++4G_0''D)\mathbf1_{L<0}]
       -3.268G_0+.443G_0^2\big\}.
 \end{aligned}
\]
Require \(R,\tau>0\) for the chosen algebraic j. Since \(D\le1.30-p^2-x\) for negative L, one may also use
\[
 \tau\ge .34045+.0524/p-.01716/j+
 .18226x^2-.26572x^4-.11355(1.30-p^2)\mathbf1_{L<0}.
\]
The unrounded constants are \(.182268,.2657079,.113544\).

## 3. Shared central signs

Apply S98zzzq §3 at \(U=V=0,\ \gamma\in\{2.56^{-2},3.06^2\}\) with the same j at both endpoints. Now \(4\beta=.76,\ 2\beta=.38,\ 40\beta=7.6\). Partition B at
\[
 1.085,\ 1.10,\ 1.115,\ 1.13,\ 1.145,\ 1.16,\ 1.18,\ 1.20,\ 1.23,\ 1.26,\ 1.28 .
\]
On each interval \(B_0\le B\le B_1\), use \(\min(.057,(.26195/B_0)^2)\) for the upper \(\epsilon\), and (S.1) at the respective adverse endpoints \(B_1,B_0\) of its nonconstant terms for upper \(1+D_*\). The signed quadratic completion and directional alternative in S98zzzq §3 give the following counts in the ten shared pressure intervals:
\[
\begin{array}{c|c|rrrrrrrrrr}
 L&p&&&&&&&&&&\\\hline
 [-.20,0]&[.83,1.375]&20&30&52&81&95&138&41&26&18&14\\
 [0,.28]&[.83,1.375]&16&25&32&35&35&37&24&22&17&14\\
 [.28,.50]&[1.015,1.15]&43&87&287&186&83&65&24&18&12&8
\end{array}
\]
The 1585 rational rectangles have first lower bound \(>.0000814\), other lower bounds \(>.0000180\). In the first two rows \(p^2\le1.284+.28\) ensures the full upper coverage.

## 4. Low-support cancellation inside the far-radius proof

For \(L\ge1.20\) use \(U=V=1,\ \eta=L\), \(I=1-(p/r)^3,\ J=1-(p/r)^2,\ h=I/p^2\). Here
\(p^2/r^2\le4/[1.08(4-1.08(1.284))]<1.42\).
Thus \(|I|\le1\). For \(p\ge1\) take \(j=.38\), since \(p^4D/r^6\le(4/27)(1.42)^3\), and for \(p\le1\) take \(j=.55\), since \(p^4D/r^6\le(L+.284)/(1+.27L)^6<.276\) (maximize in \(p^2\le1\)). This gives \(\tau\ge\tau_0+.0524/p\) with \(\tau_0=.295,.309\) respectively.

An important feature when \(p\) is small is that the bad sign of the column \(z=\nu\cdot KX_*\) forces the regression residual **away** from zero. Specifically for \(p\le.47\) the signed term \(Bh z\), which ordinarily costs \(B|h|(1.62)\sqrt D\), need not cost anything. In the second completion of S98zzzb §2 retain the residual square
\[
 \frac{\tau}{\epsilon}|aH_0\pm cKX_*|^2,\qquad
 aH_0=K(X_*+p\nu)-\nu/p,\qquad c=\frac{\epsilon Bph}{2\tau}.
\]
Either sign of the square works in the following estimate. Here \(h>0\) and
\[
 0\le c\le\frac{(.2386)(.262)}{2(.309\cdot .27+.0524)}<.231,\qquad
 1-p^2\|K\|>.324>c/(1-c).
\]
For \(z\ge0\) there is nothing to pay. For \(z<0\) the modulus of the square's normal coordinate is at least \((1-c)|z|+(1-p^2\|K\|)/p\). Its square times \(\tau/\epsilon\), keeping merely the cross product, is at least \(B h|z|\). This uses the actual frame and only the previously discarded residual of that completion.

For the transverse price \(P\) in S98zzzb §2 take \(P\le m_* p^2\), where with \(v=.90-(1+.32L)^{-2}>0\) we put
\[
 m_*^2=(3.24v)^2+(1.28\cdot1.152)^2+1.20\cdot1.152v
 \le 10.84v+2.175 .
\]
Indeed both coefficients have like sign here, so the last matrix bound in §1 applies. Thus \(m_*<3.46\), even \(<2.61\) for \(L\le20/9\) by the exact quadratic. Use \(.01716(3.06)^2<.161\) and \(B\cdot1.62<2.074\).
The S98zzzq §4 lower bound after multiplication by \(p^2\) becomes
\[
\begin{aligned}
 &(7.456-.272/p)J^2+p^4[(6.666-.359/p)L^2-.76D]-.039p^2L^2\\
 &\quad -2.074\,\mathbf1_{p>.47}|I|\sqrt D-.161 I^2D/(\tau_0+.0524/p)\\
 &\quad -[1.639p^4D/(1+.27L)^6+2.944m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
Here \(.19(1.28)+.38(1.28)(.284)/1.20<.359\).

For \(p\ge1\), \(|I|\le.61L\) and \((L+1.284)m_*^2/L^2<10.85\): for the latter use \(L(10.84v+2.175)'\le10.84(8/27)<10.84v+2.175\), then the endpoint \(L=1.20\). Dividing by \(p^4 L^2\), use \(D/L^2\le1.484/1.44<1.031\), the same completion in \(m_*\) as in S98zzzq and the total loss
\[
 .76(1.031)+.039+2.074(.61)(1.016)+(.161/.295)(.61)(1.031)
       +(.35+10.85+2.944^2/4)/4.6 <5.36<6.666-.359.
\]
For \(p\le1\) put \(s=1/L,\ d'=L+1.284-p^2\). Use \(|I|\le1,\ D\le d',\ \sqrt D\le(d'+C_*^2)/(2C_*)\) with just two s intervals, \([0,.45]\), \([.45,5/6]\), taking \(C_*=2.1,1.45\) and \(m_*=3.46,2.61\) as bounds, respectively. Split p at .47. After multiplication by \(ps^2(.309p+.0524)(s+.27)^6\), the degree-(10,10) Bernstein minimum on each of these four rectangles is \(>3.62\cdot10^{-7}\).

## 5. Interface

S98zzzs.py and S98zzzs.out check the inequalities in §§3–4 exactly. It remains to check under the same parameters the physical portions of \(L\le1.20\) with
\[
 p\le.83,\quad\text{or}\quad L\le-.20,\quad\text{or}\quad
 (L\ge.28,\ p\notin(1.015,1.15)),\quad\text{or}\quad L\ge.50 .
\]
If these are supplied, the strict centering margin forces \(EL^2=0\) and a sphere as in S98zzzq, contrary to strict contact. No exceptional sectors or larger effective dimensions are asserted here.