# S98zzzn. Shared pressure bands and tilt for the 16/17 contact, n=28 and n=29

**Scope.** The central and unbounded-radius signs below apply simultaneously to effective ranks 28 and 29 at a positive T133 maximizing 16/17 contact. We keep the hypotheses of S98zzzb, S98zzzg and S98zzzl: smooth compact convex core and both ordinary and spare-line stability. This is a **conditional moving-frame reduction**, not by itself an exclusion: the exceptional signs specified in §5 are additional inputs. No conclusions here about any other contact or effective rank.

## 1. One global frame and centering

Use S98zzzb §§1–2, S98zzzc §3 and S98zzzg–h for the differentiated fields, with
\[
 (\alpha,\beta,\sigma)=(.85,.215,.90),\qquad
 \theta=2(\sigma-r^{-2})/B,\quad r=1+BL/4,\quad
 h_5=(5/6)^4,\quad \eta=\min(h_5L_+^5,L_+).
\]
In the notation of S98zzzl put \(d=n-1,\ D_*=\epsilon S,\ \epsilon=a^2,\ B=b/a,\ D=1+D_*+L-p^2,\ 1+D_*=(d+B)b^2/B^2\). V210 gives \(b\in(.25083,.25342)\) and
\[
\begin{array}{c|crrrrr}
 n&a&\epsilon&B&D_*<&u>&p>\\\hline
 28&(.19635,.21475)&(.03855,.04612)&(1.168,1.291)&.29960&1.315&.2582\\
 29&(.19337,.2122)&(.03739,.04503)&(1.182,1.311)&.31459&1.300&.2513
\end{array}
\]
Thus \(\epsilon B>.04925,.0484\) respectively and \(\epsilon B^2/4<.01606\). Using V211 at the corresponding rank, we may take the joint bounds
\[
 \|K\|\le3.179,\quad \|K^{-1}\|\le2.410,\quad
 \operatorname{sym}K\succeq.414 I,\quad \|K-1.7592I\|\le1.630,
 \qquad |\Pi K^\top\nu|\le1.613,\quad |\Pi K^{-1}\nu|\le1.205.
\]
In fact the rank-28 full radius around \(1.7592 I\) is at most \(1.558+1.7592-1.7122=1.605\). S98zzzm, with the one radial credit taken there only, bounds the centering charge strictly by \(.040EL^2\) and \(.044EL^2\), respectively. We will pay \(.044L^2\) in both ranks locally; where an exceptional sign uses the smaller \(.040L^2\) at rank 28 the underlying uniform cost is still paid.

## 2. Spectral weight

Let \(x=L_-\), and take
\[
 m=\sqrt{.83}(1-G_0(x)),\qquad G_0=.48x^2-.215x^4+.076x^6. \tag{N.1}
\]
As a separately certified choice one may take \(G_0=.42x^2-.13x^4+.047x^6\) instead, using S98zzzn0.py and S98zzzn0.out. **One choice throughout each proof is required.** The two choices agree on nonnegative L, where all the derivatives away from the seam are also identical. At the seam \(G_0'(0)=0\), so there is no singular second-derivative charge. In either case \(x<1.252\), \(0\le G_0<1\) and \(G_0',G_0''\) are nonnegative there by the displayed polynomials.

V210 gives \(\lambda=1.53,1.52,\ \beta_0=.846,.843,\ (\lambda-\beta_0)q_0<.00757,.00831\), respectively. The split of S98zzzh §2 uses Young factors 3 and 1.5, so \(\lambda-3(\lambda-\beta_0)q_0>1.507,1.495\). Put \((\tau_{00},t_0)=(.25081,.04925),(.24085,.0484)\), respectively. Using \(\mathcal D x=-2x+2\epsilon B(1-p)\) and \(|\nabla x|^2=4\epsilon D\) where \(L<0\), we may use
\[
\begin{aligned}
 R&=.17+.83(2G_0-G_0^2)-jp^4D/r^6,\\
 \tau&=\tau_{00}+t_0/p-.01606/j+.83\big\{(1-G_0)
 [2xG_0'-\epsilon(2B G_0'(1-p)_++4G_0''D)\mathbf1_{L<0}]\\
 &\hspace{100pt} -2\lambda G_0+[\lambda-1.5(\lambda-\beta_0)]G_0^2\big\}.
\end{aligned}
\]
Only for the joint central signs, replace \((\tau_{00},t_0)\) by the second pair and the last two terms inside braces by \(-3.06G_0+.504G_0^2\). On \(0\le x\le.24\), bound the terms separately by endpoints: \(G_0,G_0'\) increase, \(G_0''\) decreases. Everywhere require \(R,\tau>0\) for the chosen algebraic j. This split depends on a single global m, not the local choices of j or quadratic completion.

## 3. Central signs

Use \(U=V=0\), the S98zzzg §4 and S98zzzj §3 polar calculation at both endpoints \(\gamma=2.410^{-2},3.179^2\) with the same j and same tangential correction at both endpoints. Partition B at
\[
 1.168,\ 1.175,\ 1.182,\ 1.19,\ 1.195,\ 1.2,\ 1.21,\ 1.22,\ 1.23,\ 1.24,\ 1.25,\ 1.27,\ 1.29,\ 1.311 .
\]
On each \([B_0,B_1]\), if \(B_0<1.182\) take \((d_+,t_+)=(27,1.29960)\), otherwise \((28,1.31459)\). Use simultaneously
\[
 t_*=\min(t_+,(d_++B_0)(.25342/B_0)^2),\quad
 \epsilon_+=\min(.04612,(.25342/B_0)^2)
\]
as upper bounds on \(1+D_*\) and \(\epsilon\). Enclose the coefficients of S98zzzl §3 with \(\beta=.215,\ 4\beta=.86,\ 2\beta=.430,\ 40\beta=8.60\), using \(D_+=t_*+L_{\max}-p_{\min}^2\). As there, the bracket in the G coefficient is bounded below by the minimum of the five Bernstein coefficients of
\[
 (2/\epsilon_++1.25B_0^2-B_1/p_{\min})L_+^4-
 [20-10B_0+2B_1(t_*-1)/p_{\min}]L_+^3-20(t_*-1)L_+^2.
\]
In each whole completed square first take \(R_*,\tau_*\) as rectangle lower bounds, retaining \(c=B^2/(4R_*)\) and using \(d_0=.01606/\tau_*\). In particular keep \(2c\theta p^2=B(B\theta)p^2/(2R_*)\) when bounding the coefficient of \(z=z_1(p-r)\) in the gradient column \(C=C_0 L+C_1 z\).

**Signed completion.** For \(A>0\) use its lower bound, and \(X_0=D_+/(4A)\). In the resulting quadratic \(g L^2+m_* Lz+y z^2\), take
\[
 g=G-X_0|C_0|_{\max}^2,\quad y=Y-X_0|C_1|_{\max}^2,\qquad
 [m_-,m_+]=[H]-2X_0[C_0][C_1],
\]
where G and Y denote lower bounds and brackets denote intervals. This uses the upper bound \(X_0\) **before** expanding the squared column. Check \(A,g,y,4gy-\max(m_-^2,m_+^2)>0\). Alternatively when \(0\notin[L]\), form the interval \([k]=[z_1]([p]-[r])/[L]\) and check
\[
 f=\min_{k\in[k],\,m_*\in\{m_-,m_+\}} (g+m_*k+yk^2)>0
\]
by endpoints and the vertex, recording \(A,f,f,f\).

**Tangential alternatives.** For \(L\le0,\ p_{\min}>r_{\max},\ D_+<.24\), take either the V204 tilted column \(\chi>0\) or the V207 linear column \(b_0>0\), never both. Let \(g_-,g_+\) now bound \(1.7592-B/(2p)\) in \((0,1.630)\); require \(R_*>\chi D_+\). As in S98zzzl, before the polar comparison change A to \(A'=A+\chi p_{\min}^2\), change C by \(-2\chi p(1.7592-B/(2p))-b_0 p\) and add at least
\[
 \Delta=D_+\left[
 \chi g_-^2-\frac{\chi R_*}{R_*-\chi D_+}(1.630)^2-
 b_0\left(\left(\frac{B_1}{2p_{\min}}-.414\right)_+
          +\frac{b_0D_+}{4R_*}\right)\right]
\]
to the constant coefficient. Here \(z>0,\ L\le0\), so use the upper bound on H in \(HLz\); enclose \(z\) by \([z_1]([p]-[r])\). With the adjusted column, check
\[
 F=\inf_{\rm box}(GL^2+HLz+Yz^2)+\Delta-
 \frac{D_+}{4A'}\sup_{\rm box}|C|^2>0
\]
using independent interval bounds on the summands. Record \(A',F,F,F\). This uses the uncompleted G,H,Y and the **full** centered radius.

The nonempty rectangle counts in increasing pressure order for (N.1) are
\[
\begin{array}{c|cc|rrrrrrrrrrrrr}
 L&p_{\min}&p_{\max}&&&&&&&&&&&&&\\\hline
 [-.24,0]&.83&-&158&160&192&193&193&181&150&128&105&89&78&50&35\\
 [0,.27]&.83&-&335&331&418&411&396&335&251&178&117&58&38&29&23\\
 [.27,.29]&.83&1.22&11&11&14&13&13&11&10&10&9&7&8&5&5\\
 [.29,.32]&1.015&1.22&8&8&10&10&10&10&8&8&6&6&6&5&5\\
 [.32,.47]&1.015&1.15&129&119&468&150&111&77&40&27&21&18&18&12&10
\end{array}
\]
A dash means \(1.348\), since \(p^2\le1.31459+.47\). Of the four recorded signs on each of the 6059 rectangles the first exceeds .0005217 and the others exceed \(7.10\cdot10^{-7}\). For the alternative multiplier in §2, only the first row differs, with counts \(152,154,186,189,186,179,149,123,103,85,74,50,35\), first minimum above .0002675 and the other three still above \(7.10\cdot10^{-7}\).

## 4. The support-sensitive far tail

For \(L\ge6/5\) use S98zzzk §4 with \(U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\). Take \(j=.4,.53\) according as \(p\ge1,\ p\le1\), since \(p^4D/r^6<(4/27)(1.39)^3<.398\) by S98zzzm and \((L+.315)/(1+.292L)^6<.250\) in the second case. Then \(\tau\ge\tau_0+.0484/p\), with \(\tau_0=.2007,.2105\), respectively. For the transverse column use
\[
 2(1.613)(.90-r^{-2})+1.205B(.90)
 \le m_*=4.326-3.226/(1+.32775L)^2.
\]
For the \(X_*\) column use \(m_1=1.630,\ \kappa=1.7592,\ Bm_1<2.137\). When \(p\le1,\ L\le25\),
\(c/b_0\le .01606\sqrt{26.315}/[1.168(.2105+.0484)]\), so
\(.01606(\kappa^2+m_1^2+2m_1\kappa^2 c/b_0)<.137\). Take \(\delta=.137\) there, .163 elsewhere by \(.01606(3.179)^2<.163\). The lower bound after multiplication by \(p^2\) is
\[
\begin{aligned}
 &(9.215-.279/p)J^2+p^4[(9.323-.430/p)L^2-.86D]-.044p^2L^2\\
 &\quad -2.137|I|\sqrt D-\delta I^2D/(\tau_0+.0484/p)\\
 &\quad -[1.719p^4D/(1+.292L)^6+3.016m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
Here \(.215(1.311)+.430(1.311)(.315)/(6/5)<.430\). For \(p\ge1\), \(|I|\le1,\ |I|\le.68 L\), and \((L+1.315)m_*^2/L^2<12.41\) by the endpoint \(L=6/5\) and \(2Lm_*'\le12.904(4/27)<m_*(6/5)\). Thus after division by \(p^4L^2\) the loss is bounded by
\[
 .86(1.315)+.044+2.137(.68)(1.147)+.813(1.315)(.68)+
 (.44+12.41+3.016^2/4)/4.6 < 6.86 < 9.323-.430 .
\]
For \(.2513\le p\le1\), in place of charging every point the same upper \(\epsilon\), keep \(p=au>1.30a\). On the first two of the three p-intervals
\[
 [.2513,.26],\qquad[.26,.271],\qquad[.271,1]
\]
replace \(9.215,9.323\) by \(.425(1.30/p_{\max})^2,\ .430(1.30/p_{\max})^2\). Use \(|I|\le1,\ s=1/L,\ d'=L+1.315-p^2,\ \sqrt D\le(d'+C_*^2)/(2C_*)\), with the five s-intervals and \(C_*\) in S98zzzk §4. Multiply by \(ps^2(.2105p+.0484)(s+.292)^6(s+.32775)^4\). The degree-\((14,10)\) Bernstein minima over the five s-intervals exceed \(6.05\cdot10^{-9},6.65\cdot10^{-9},2.38\cdot10^{-9}\) on the three p-intervals, respectively.

## 5. Exact remaining interfaces

With the same parameters in each rank, the nonnegative complement to §§3–4 consists only of points covered by
\[
 0\le L\le1.20,\qquad
 p\le.83\ \text{or}\ (L\ge.29,\ p\le1.015)\ \text{or}\
 (L\ge.27,\ p\ge1.22)\ \text{or}\ (L\ge.32,\ p\ge1.15)\ \text{or}\ L\ge.47 .
\]
Use V213 at n=28 and its n=29 counterpart once verified. On the negative side one still needs all \(L\le-.24\) and also \(-.24\le L\le0,\ p\le.83\), with the **same** spectral multiplier as in the first row of §3. A single globally specified extension to \(x>.24\) matching value and first derivative at .24 suffices if its derivatives are charged in §2, but arbitrary switching between two completed signs is not justified. With these remaining signs, S98zzzb §5 contradicts stability since \(EL^2>0\) for a nonround contact and the centering cost has strict slack. No such closure is asserted here without those inputs.
