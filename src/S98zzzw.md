# S98zzzw. Move the adverse skew charge on the short-radius shoulder

Use exactly S98zzzu, (U.1)–(U.4), V224 with \(\|K^{-1}\|\le2.47,\ \|K-1.94I\|\le1.76\), and S98zzzv. Keep \(\alpha=.85,\ \beta=.21,\ \sigma=.90\) and the multiplier and taper unchanged. In addition **subtract the single zero integral**
\[
 B E[(K^\top-K)\nu\cdot Q]=0,\qquad
 Q=f p^2W,\qquad f=1.20(L_- - .12)_+ .
\tag{W.1}
\]
Here \(W=\mathcal W\) as in S98zzzb, \(X=X_*\). In particular there is no shift for \(L\ge-.12\); the S98zzzu comparison on its entire region is unchanged.

## 1. Short radius away from low support

We prove the strict lower sign on
\[
 -.91\le L\le-.40,\quad .65\le p\le1.10,\qquad\text{and}\qquad
 -.40\le L\le-.12,\quad .72\le p\le1.10
\]
intersected with the physical domain. Here \(p^2\le1.326+L\), so neither \(L<-.91,\ p\ge.65\) nor \(p>1.10,\ L\le-.12\) is physical.

Apply (V.2) with \(U=V=0\), so the entire tangential price is used. Put
\[
 c=B^2/(4R_*),\qquad d_0=.01716/\tau_*,\qquad
 \widehat\theta=\theta+f,\quad \theta=2(.90-r^{-2})/B .
\]
Take lower bounds \(R_*,\tau_*>0\) before expanding the three whole squares. The advantage is that \(\theta<0\) here: what was a large adverse \(\theta^2p^4\) becomes \(\widehat\theta^2 p^4\), with a new tangential charge proportional to D, small precisely where the former square was most expensive.

Relative to the S98zzzu §3 central calculation, **do not** change the primitive \(\theta\), field test or the unmixed coefficient \(B\theta p^2\). Make only the following changes:
\[
\begin{aligned}
 A={}&1.15+B\theta p^2-c\widehat\theta^2p^4-cDf^2p^2
                 -d_0\bigl(.90(2.47)p^3+fp\bigr)^2,\\
 C={}&B(p^{-2}-.90p^3+B\theta/2)+.84p^3L
 - .85B h +2c h\widehat\theta p^2+2d_0(.90)p^4 h .
\end{aligned}
\]
Here \(h=p^{-2}-pr^{-3}\) and the effective linear expense is
\[
 \left(|C|+2d_0(3.40) f p^2 |h|\right)\sqrt D\, |W|.
\]
Indeed the second price in (V.2) is pure \( |W|^2\); in the third price bound \(|.90p^3K^{-\top}W+fpW|\) by the sum of the norms. In its product with \(phKX\), keep the exact \(K^{-1}K=I\) cancellation in the first part and bound only the second by Cauchy. Consequently the constant coefficient \(E_0\) in the S98zzzb calculation is unchanged, with full norm \(3.40\) in its \(d_0\) debit. No coupled polar endpoint bound on the inverse price is needed.

## 2. Two-variable signs and the remaining interface

In the standard notation
\[
 z=(p/r^2-1/p)/2=z_1(p-r),\quad
 z_1=(1+r/p)/(2r^2),\quad h=-Tz,\quad T=2/p+2p/[r(p+r)] .
\]
Write \(C=C_0L+C_1z\) as in S98zzzu: neither \(C_0\) nor the unshifted portion of \(C_1\) changes. Replace \(\theta\) by \(\widehat\theta\) **only** in the term \(2c\theta p^2\) within the bracket multiplying \(T\), and enlarge the \(C_1\) interval by
\[
 \big[-2d_0(3.40)fp^2T,\;2d_0(3.40)fp^2T\big] .
\]
This accommodates the absolute linear expense exactly, by taking the larger absolute endpoint of the interval perturbation of C. In particular it does not assume a sign for \(h\) or \(C\). Use the same common pressure cuts, upper bounds, whole-square ordering and determinant or \(z/L\) criterion as in S98zzzu (no denominator singularity here). The first term in \(A\) involving c is evaluated as \([B\widehat\theta]^2 p^4/(4R_*)\).

S98zzzw.py and .out check these rational estimates, with respective counts in the eleven pressure bands
\[
\begin{array}{c|rrrrrrrrrrr}
 [-.91,-.40]&95&134&230&409&841&819&232&104&74&39&24\\
 [-.40,-.12]&171&233&367&570&787&490&208&134&95&54&45
\end{array}
\]
The 6155 rectangles have \(A>.0000882\), all remaining recorded margins \(>.00000655\).

For \(L\le-.12\) **below** the indicated p thresholds, the same shift can instead be charged by leaving the projected columns explicit. Suppose the fraction \(U_\theta\) of the normal pairing with \(-\theta p^2W\) is expanded and \(U_\theta\ge.60\). By (W.1), the associated projected vector, after factoring \(Bp^2\), is
\[
 \left[U_\theta(-\theta)-f\right]\Pi K^\top\nu+ f\Pi K\nu .
\]
Both coefficients are nonnegative: writing \(t=BL_-/4\), the required inequality \(f\le.60(-\theta)\) follows from
\[
 (.90-.12B+4t)(1-t)^2\le (4.7608)^3/108<.999117.
\]
Thus its norm is bounded by \(1.76 U_\theta(-\theta)\) as before, since both columns are bounded by the same centered operator norm. This argument is valid with a separate triangle-inequality price (e.g. \(V=0\)), **not** automatically with a K-transpose-only correlation or V212 angular discount. It uses the zero integral exactly once; no tangent price has been spent in this alternative. All other regions have \(Q=0\). This reduces the S98zzzu §5 exception to these lower p regions and those at \(L\ge-.12\); it is not by itself an exclusion.