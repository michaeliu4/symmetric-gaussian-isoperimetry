# G160. Effective transfer at arbitrary supporting pressures

Write \(c=\pi^{-1/2}, m=1/2+\Delta\) and set
\[
                 \Delta_0=.0000944,\qquad N_0=49873919.
\]
For \(0<\Delta\le\Delta_0\), \(I_\infty(m)=\min_{n\ge1}j_n(m)\) and all finite attainers are centered balls in winning ranks times free directions, up to rotation and null sets. At half \(I_\infty=c\) with no finite attainer. For prescribed \(N\ge N_0\) the exact value on \(0\le\Delta\le\Delta_0\) is \(\min_{1\le n\le N}j_n(m)\). Also \(I_N=I_\infty\) on \(\Delta_0\le\Delta<1/2\) for those N, **without** identifying the value in any remaining gap. Use complements below half.

The point of this step is to **exclude a pressure jump** before transferring G158–159 to actual masses. No extremal pair or maximizing-knot assumption is made. The geometric inputs are G029, R27, B038, B053, T120, T124–129, G128 and the arbitrary-pressure rigidity G145/G158/G159 (at the nodal intercept of G150). All the short polynomial checks below use the binomial Bernstein transform in G126, and ordinary shifted powers on a final unbounded interval. Source and coefficient minima are in **geometry-G160-replay** and **geometry-G160-output**. Decimals are rationals throughout.

### 1. Initial pressure and shifted chord

Use G152 §1 with \(x_0=\Delta_0,\ B=.064729\), the **same** seven/eight crossing anchor and the same two trial slopes. In order \(L,c_+-L,g,g',y,g-y,W\), the minima of the Bernstein coefficients are bounded below by
\[
\begin{array}{c|rrrrrrr}
3&.54973&.001394&.064729&3.49&.03087&.03385&.000629\\
3.49&.54973&.0000459&.064729&3.4868&.01423&.05049&.0000394.
\end{array}
\]
The first slope licenses the second test. The second gives
\(p_0+\int_0^X g+1.5x_0^2-c_+>.000001084\), impossible. Thus the negative right derivative b of the dimension-free profile is \(<.064729\) at \(\Delta_0\). Monotonicity and right continuity give \(b< b_*:=.06473\) up to and just beyond \(\Delta_0\).

### 2. Extending the actual-minimizer inputs

The parameter \(b_*\) slightly exceeds the old constant .06454, so both the geometric and the scalar inputs require checking. For a.e. \(\Delta\) in this punctured interval use the compact smooth convex essential minimizing core of G128 §2, with \(0<b\le b_*\) and \(d+1\) its rank. By T129 §4 the left side bounding (124.4) is now at most \(3b\), since \(P_{\rm Gauss}\ge c-b\Delta\). The rest of T124–125 holds without its signed sweepout input:

* \(X<.147,\ C=2+X<2.147\). In the putative bad direction, \(v_0(1.30b)/b=3(1-3b)/(2-4.70b)>1.425\) and \(v_0'>-.08\) for \(X\ge1.30b\). The T124 contradiction at \(X\ge1.30b\) uses the lower bound \(1.329\cdot1.30+.75\cdot1.425+(1-2.725b_*)^2/(2+b_*)>3.124\), more than 3. Otherwise \(1.30+\sqrt{1.30/(1-b_*/2)}<2.46\), as before. Hence \(S\prec3T,\ Z\prec3M\) by the same argument for both tensors.
* In T126 write \(x=X/(b\zeta)\). Then \(x\le(1-3b_*)^{-1}<1.241,\ x+\sqrt x<2.356\). The bracket at the end of T129 §4 is still \(>.40\): on \(\sqrt x=u\le.89\) the derivative in b of the polynomial f there is at most \(.0632u^2+.915u^4-u\le0\), and the quartic Bernstein minima of \(f(\cdot,b_*)\) on \([0,.6],[.6,.89]\) exceed .00647 and .00231, respectively; the \(u\ge.89\) argument is unchanged. Thus \(\zeta\le7.5b,\ X<9.31b^2,\ G=E[(s-1)^2(s+1)]<17.68b^2\).
* The localization loss in T126 is now at most
\[
 .075(17.68b_*^2)\left(\frac{2}{1-3b_*}+\frac{9.31b_*^2}{(1-3b_*)^2}\right)<.01413 .
\]
Consequently (126.1) still has coefficient 1.015, and \(1.015b_*/(1-4b_*)<.089\). No use of (126.2) is necessary. T127's gradient cancellation and off-half signed tube bound in G128 therefore apply.

### 3. Uniform scalar reserve

For T127's original \(\Xi\) the following holds over **all** \(s\ge0,\ 0\le\alpha\le1\):
\[
\begin{array}{c|cccc}
 Z&.06473&.042&.021&.011\\
 \Xi/b^2\text{ lower bound for }0<b\le Z&.011&.037&.10&.19.
\end{array}
\]
The second and fourth entries follow from G152. Here is the independent check of the new pressure range and the third entry.

* For \(s\le.8\), extend the **first part only** of G126 to \(b\le b_*\). In case II replace \(\theta/400\) by \(\theta b_*^2\), so the new row at \(\theta=1\) has lower bounds \(.097,.208,.674,49.6,1822\) on the five successive intervals. All other rows are unchanged. Use G151's low comparison with \(M=1.071s h^2+P\), since \(1.015/(1-.8b_*)<1.071\). Its two polynomial columns have lower bounds \((.485,24.35),(.391,28.86),(.0416,1.56)\), preserving the full .307.
* On \(s\ge1.65\) use T128, replacing B by \(b_*\). The four column minima for its residual are at least \(.001,.0303,.239,.001\). Positive lower bounds for \(N_0,N_1\), respectively, in T128's notation are \((.209,210,2538,16596,319664,.046)\), \((.054,29,430,3232,75789,.011)\). The whole .307 is again free.
* In S98k's two intermediate chambers use the **same** Chebyshev rows with \(b=b_* t,\ 0\le t\le1\). Insert radial cuts \(1.31,1.44,1.54,1.60\) between 1.2 and 1.65. Initial margin \(>.000585\), residual \(>.00000607\), cleared scalar \(>.000002771\) follow by its coefficient transform. In particular \(\Xi>.000002771(9/5)^6\) as in G151, enough in both cases.
* On \(s\in[.8,1.2],\ \alpha\le.35\), V87 §1 holds through .065. Use G151's \(e(r)\) and its **exact unrounded** tangent quadratic Q through \(t=.35/Z\), with \(r_0=2.8\) at .06473 or \(2.55\) at .021. In both cases \(Q_1<0,\ -Q_1 t-2Q_0>0\), so \(Q/r^2\) increases beyond t. With these coefficients replacing G151's and the respective reserve replacing .19 there, the alternating lower bounds for its \(p^3A,\ p^4(4AD_1-B^2)\), degrees 12 and 19, are
\[
\begin{array}{c|rr|rr|rr}
 Z&\multicolumn{2}{c|}{[.8,1]}&\multicolumn{2}{c|}{[1,1.03]}&\multicolumn{2}{c}{[1.03,1.2]}\\
 .06473&.846&1.681&1.895&.0473&2.085&.807\\
 .021&1.111&2.046&2.402&1.862&2.644&60.55
\end{array}
\]
using eight equal subintervals in each column pair. This proves the claim by completing the square.

### 4. Bootstrap in pressure at the same mass

By B038 on the effective rank and the median bound as in G128,
\(b>1/(3\sqrt{d+1/3})\), so \(d\ge27\) even at the enlarged pressure. With \(R-d/R=b,\ r=R/\sqrt d\), \(r\le1+b_*/(2\sqrt{27})+b_*^2/(8\cdot27)<1.00625\). Consequently for \(f=.455+.35s\),
\[
 (Ef)^2/U\ge(.455+.35/r)^2/(r\sqrt d)>.640/\sqrt d,\qquad
 b(Ef)^2/U-.307b^2>.013b^2
\]
by \(b\sqrt d\le2\). Given a reserve \(\varepsilon\) from §3, (122.2) with this reserve retained gives
\[
 (\varepsilon+.013)b^2<
 4[1-(c-1.5b\Delta)/P_{\rm Gauss}]\le6b\Delta/c ,
\]
since \(P_{\rm Gauss}\le c\). Thus successively
\[
 b<444\Delta<.042,\quad b<213\Delta<.021,\quad
 b<95\Delta<.011,\quad b<52.5\Delta<.005 .
\]
These comparisons are strict at \(\Delta_0\) and so persist on a slightly larger interval. This is a pointwise bootstrap at regular masses, not continuation of a particular winning core. Monotonicity and right limits therefore put **every** supporting pressure in \((0,.005)\) for \(0<\Delta\le\Delta_0\).

G150 §1 supplies the intercept \(c\le C\le c+.3b^2\), \(\gamma=b\), and nodal heights \(Z_z\le1\) with no selected-knot hypothesis. In G159 §1 the price for \(.06<x\le.10\) is the real-angle V97 §1 estimate, without any interpolation debit. G158–159 now give \(P_{\rm Gauss}+b\Delta\ge C\) strictly unless round, while dimension-free optimality gives the reverse. Finally apply G150 §2 with \(4/(9\Delta_0^2)<49873919\), yielding the conclusions stated above. No free line for an arbitrary prescribed minimizer was assumed.