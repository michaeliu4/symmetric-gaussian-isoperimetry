# B098. Real-angle double contact through .30 at pressure .15

**Scope.** At a true positive T133 maximum-gap pair, assume \(.10<b\le.15\), with \(C,\gamma\) the R179 nodal tilt. In B095's real-angle and radial notation, for \(0\le a\le.30\) and every \(s\ge0\),
\[
 4(1-Y_a(s))\ge4(1-Z_a)+d_a(s^2+bas-1)
 \frac{C_0-kw}{R(R+B)[1+ba/(s+\sigma)]},\qquad
 k=3.15a^2+2.75ab+2.55b^2 .
\]
Use \(R=(1+s^2)^{1/2}, B=(1+\sigma^2)^{1/2}, w=1-B/R,\ C_0=4+a^2b^2\). Outside the active height interval \(I_*\),
\[
 4(1-Z_a)\ge .248\,\mathrm{dist}(a,I_*)^2.
\]
The same height inequality holds at the endpoints inside the aperture; it is not asserted inside the interval. One may use the sharper original B095 on its original range. This is a pointwise radial input, neither an angular/chord comparison nor a proof of the integrated pressure extension.

### Tilt and slope

Here \(\xi=a\sigma\le.30,\ b\xi\le.045,\ d_{\rm real}=(1-b\xi)/\xi^2\ge .955/.09\) in T131. Write \(Z_a=(C-\gamma/2)Y_{\rm tot}(\xi)+\gamma D(\xi)\). With \(C\sqrt\pi e^{b^2/4}\le1.0095\), \(1-.0867b^2\le Z_0\le1\) from B095, and \(0<D'\le1/6\), the total-integral log bounds give
\[
 Z_a\ge1-.0867(.15)^2-1.0095\frac{.09}{12\cdot.955}>.990,
 \quad
 Z_a\le1+1.0095(e^{.000089}-1)+1.001917\frac{.15\cdot.30}6<1.0077 .
\]
Indeed \(0\le L(\xi)-L(0)\le .15^3\cdot.30/(12\cdot.955)<.000089\), and \(-1/(12d_{\rm real})\le J\le0\).

With \(1\le u\le1.023\) one has \(0<\tau\le u/(1+u)<.506\). In R161 (161.2), \(D_0\ge1-(.023/2.023)^2\) (the positive quadratic exceeds the negative quartic, and \(T_2>0\)). Also \(0\le D_1\le .54(a+b)\): the \(b\) coefficient is at most \(4u/8\), \(-T_1<.126\), and \(-T_1>.12>.09T_2\). The rational Stein recurrence is replayed on \([1,1.024]\). The error bound there is
\[
 4(1.023)\big[(5/4)(1.0077)(.09)^3
             +8(.150288)(.30)^5(.506)\big]<.0099 .
\]
It follows that \(d_a>.979\), since \(|bZ_a-\gamma|/b<.011917\); in particular \(e=4(bZ_a-\gamma)/(bd_a)\) lies in \([-.06,.06]\).

### Matched radial double zero

As in B095, the R160 response polynomials \(A,N\) are affine in the common \(k\) at fixed \(B,C_0,e\). Test only \(k=0,.464625\), with the synchronized endpoint boxes
\[
 \begin{split}
 T&\in[4-k-.06,\ 4.002025-k+.06],\\
 U&\in[1.398(4-2k),\ 1.415(4.002025-2k)],\\
 Z&\in[1.955k,\ 2k].
 \end{split}
\]
Here \(Z=kB^2\) is the response coefficient, not the normalized height. The companions specify cuts and degree-six Bernstein coefficients. For A, \(12.30-A\) has coefficients \(>.37291\) on the six subintervals; for N, \(10.72L-N\) has coefficients \(>.13318\), where \(L\) is the inscribed polygon in \(\sqrt{1-v^2}\). The endpoint ordinates are rounded down and checked by rational squaring. For D, monotonicity in \(v\) and its exact value at one give
\[
 D\le(3B-2)C_0+(2-6B+4B^2)k+2e<9.811 .
\]
The budgets \(2\cdot1.955(3.15,2.55,2.75)>(12.30,9.811,10.72)\) suffice for the R160 derivative sign and R159 matched double-zero criterion. The cross coefficient \(2.75ab\) keeps the common \(k\) throughout this larger aperture.

### Height away from the two active nodes

The B095 concavity inequality from T131 with \(d_{\min}=.955/.09\) yields \(-Y_{\rm tot}''/\sqrt\pi>.15388\) in \(\xi\); the corresponding Mills/Jensen estimate for the exterior gives \(-D''>.02617\). The constants follow by substituting \(a=.30\) into the displayed bounds of B095 §1. Using \(C-\gamma/2>.489,\ \gamma>.0998083\) and \(\xi'\ge.955\), the weighted curvature outside the secant of the two active nodes gives the distance-square coefficient at least
\[
 2(.955)^2\bigl(.489\sqrt\pi\cdot.15388+.0998083\cdot.02617\bigr)>.248 .
\]
The secant is at the exact common nodal height, not an approximation of the discrete envelope.
