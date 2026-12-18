# S98zzzp. Center only the positive displacement; a family inequality for earlier knots

**Scope.** This is an analytic price for the moving-frame hierarchy, not a knot or rank exclusion. Assume the ordinary and spare-line smooth compact convex core hypotheses and support/radial identities used in S98zzzb §§1–2 and S98zzzc §3, in any effective dimension \(d+1\). Use
\[
 U=Eu,\quad a=1/U,\quad\epsilon=a^2,\quad B=b/a,\quad p=au,\quad
 S=E|Y-U\nu|^2>0,\quad D_*=\epsilon S=(d+B)\epsilon-1,\quad
 L=\epsilon\ell=\epsilon (|Y|^2-E|Y|^2),\qquad D=1+D_*+L-p^2\ge0.
\]
Fix \(\alpha=.85,\ 0\le\beta\le.17,\ r=1+BL/4\), with the unshifted ordinary test \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), and the same radial credit as S98zzzc, taken just once. Any taper in the radial term for which the S98zzzb integration by parts is justified preserves this price. Assume
\[
 1\le B\le1.19,\quad 0<D_*\le.24,\quad p\ge .24,\quad
 .2591\le b\le.26195,\quad 0<a\le.2581.
\]
We prove the following bounds on the combined charge divided by \(E L^2\):
\[
\begin{array}{ll}
 \text{without any further smallness hypothesis:} & <.104D_* B^4;\\
 \text{if }\Lambda\le .09 D_*: & <.079 D_* B^4.
\end{array}                                                    \tag{P.1}
\]
In particular, for \(d\le19\) the first gives \(<.031\). For \(d\le19,\ D_*\le.20\), it gives \(<.028\), or \(<.021\) using the second bound. More sharply, for the same \(d\le19,\ D_*\le.20\),
\[
 a\ge.221,\quad \Lambda\le.45(.2581-a)
 \qquad\Longrightarrow\qquad \text{charge}/EL^2<.0177.       \tag{P.2}
\]
Here \(\Lambda=1-ab-Eq\) is the support Jacobi quantity with \(2E(p-1)^2\le\Lambda\). No relative \(\Lambda/D_*\) bound is required for (P.2). These prices can therefore be applied to the whole 15/16 pressure window in any subfamily satisfying the displayed hypotheses, including arbitrarily small S. The argument gives explicit formulas rather than a chart for each dimension.

## 1. A radial lower bound and the one-sided moment

Put \(F=(p-1)/\epsilon,\ v=EF^2/S,\ v_+=E F_+^2/S,\ k=E\ell^2/S,\ \xi=EF\ell/S\). From the radial drift as in S98zzzc,
\[
 k=2(1-\epsilon v)+B\epsilon\xi,\qquad
 0\le\xi\le\sqrt{vk},\quad \xi-v\le k/4,\quad
 k\le 2/(1-b^2/8)<2.018 .
\]
In fact \(k>1\), without a relative moment estimate. Set \(e=\epsilon v=E(p-1)^2/D_*\), so \(ED=(1-e)D_*\). Multiply \(p^2-1=D_*+L-D\) by \((p-1)/(p+1)\) and integrate. Its expectation as a multiplier is nonpositive by Jensen. The D term costs at most \((1-.24)ED/(1+.24)\) and the L term at most \(\sqrt{EL^2 E(p-1)^2}/(1+.24)\). Thus
\[
 1.24e\le .76(1-e)+\sqrt{\epsilon k e}.
\]
For \(k\le1\) one has \(e\ge1/2\), hence \(1.24\le .76+\sqrt{2\epsilon}\), impossible. If using a bound on \(\Lambda\), we may also take \(k\ge 2-\Lambda/D_*\).

Only the **positive part** of F will cost anything. The identity
\[
 2(p-1)=L+D_*-|aY-\nu|^2
\]
gives
\[
 \frac{v_+}{B^2}\le
 \min\left\{\frac{k}{4B^2}+\frac{D_*}{4b^2},\quad
             \frac{\Lambda}{2b^2D_*}\right\}.                 \tag{P.3}
\]
This avoids squaring a possibly large negative support displacement. It is also valid without the second alternative.

## 2. One-sided compensation in the two-mean identity

We claim
\[
 \frac{p-1}{2pr^2}(p-r)^2+
 2(p/r-1)(1.5+.5/r)(r-1)^2
 \le .108(p-1)_+^2+.608(r-1)^2.                               \tag{P.4}
\]
Indeed \(p^2/r^2\le4/(4-1.24)\): for nonnegative L maximize \((1.24+L)/(1+L/4)^2\), and for negative L use monotonicity of \((1.24+L)/(1+1.19L/4)^2\). Thus \((p-1)/(2pr^2)\le.108\) by maximizing \((p-1)/(2p^3)\) at \(p=1.5\).

* For \(p\le r\), the second term is nonpositive and the first is either nonpositive or bounded by \(.108(r-1)^2\). For \(r=1\) the claim is direct.
* For \(p>r>1\), put \(w=(p-1)/(r-1)>1\). It suffices to show
\(2(p/r-1)(1.5+.5/r)-.108(2w-1)\le.608\).
For \(w\ge1.48\) use \(p/r<1.204\). For \(r\ge1.7\) use \(p/r\le\sqrt{4r-2.76}/r\le\sqrt{4.04}/1.7\). Otherwise use \(4(p/r-1)\le4(w-1)(.70/1.70)\) and evaluate the affine bound at \(w=1.48\).
* For \(r<p\le1\), use \(p/r\le1/(1-1.19(.24)/4)<1.077\) by \(p\le\min(1,\sqrt{1.24+4(r-1)/1.19})\) and monotonicity up to the crossing. Also \(r>1-1.19(1.24)/4>.63\).
* For \(r<1<p\), set \(x=p-1,\ y=1-r\). Then \(2x+3.35y\le.24,\ r>.928\), and \((p/r-1)=(x+y)/(1-y)\le.12\). The multiplier \(x/[2(1+x)(1-y)^2]\) is at most \(.12/2.24<.054\): at fixed y use \(x=.12-1.675 y\) and differentiate in y to see the maximum is at zero. Now use
\[
 .054(x+y)^2\le .108x^2+.108y^2,\qquad
 .108+2(.12)(1.5+.5/.928)<.608 .
\]
This proves (P.4).

In S98zzzm §2 replace (M.1) by (P.4). With \(c_i=E(p^i\phi)/(\epsilon S)\) and \(J=.11275k+.054v_+/B^2\), the result is
\[
 c_2\ge-B^2k/32,\qquad
 (c_1+c_2)/2\le B^2J-.375B\xi.
\]
Put \(t=\xi/B\ge0\). For the radial test use \(1+1.01\epsilon<1.068\), valid since \(k<2.018\). By the two-mean square in S98zzzc, after the one radial credit the desired charge ratio is at most \(2D_*B^4/k\) times
\[
 \mathcal C(k,t)=.85\max\{(k/32)^2,\ (J-.375t)_+^2/.75\}
             +.17(1.068 t-t^2)_+ .                            \tag{P.5}
\]
Here the actual radial coefficient after division by \(B^4\) is \(\beta/B^2\le.17\).

## 3. Rank-free price and a sharpened 15/16 corollary

For the first inequality in (P.1), use \(J\le.12625k+.0135(.24)/.2591^2\) by (P.3). For each \(t\) the resulting upper bound on \(\mathcal C/k\) is convex in k (on the positive branch expand the squared affine expression divided by k, matching derivative zero at the cutoff). Check just \(k=1,2.018\). The first alternative in (P.5) gives at most
\(.85(2.018/32)^2+.17(1.068)^2/4<.05186\), even before dividing by \(k\). At \(k=1\) one may use \(J=.175\) as an upper bound. The second alternative increases until the positive part disappears, on \(0\le t\le.175/.375\), since its derivative at the right endpoint is positive and its quadratic coefficient is negative. At and beyond the cutoff the first alternative suffices. At \(k=2.018\) use \(J=.30304\); both nonconstant coefficients are negative until cutoff. Thus
\(2\mathcal C/k<.104\).

If \(\Lambda\le.09D_*\), then \(k\ge1.91,\ J\le .11275k+.0362\). On that range the first alternative is smaller than \((.85/.75)J_{\rm up}^2\) even with its full radial term, and the second decreases to cutoff. The ratio \(J_{\rm up}^2/k\) increases, giving
\((8/3)(.85)(.11275(2.018)+.0362)^2/2.018<.079\).
For the rank corollaries, \(D_*B^4\le\min\{D_{\max} B^4,(19+B)(.26195)^2B^2-B^4\}\); the second expression decreases for \(B\ge1\). Split at \(B=1.055,1.072\) when \(D_{\max}=.24,.20\), respectively.

To prove (P.2), if \(D_*\le.10\) the first bound in (P.1) and the same split at \(1.121\) give \(<.01643\). Otherwise \(k>1.83\). With \(X=.2581-.2591/B\) and
\(V=\min(.0675,.181 X/D_*)\), use \(J\le.11275k+V\) by (P.3). The second bound uses the pressure premise and \(.054(.45)/(2(.2591)^2)<.181\). If necessary raise this bound to .214; then the first alternative in (P.5), including its entire radial term, is below \(.85(.214)^2/.75\), and the second decreases up to cutoff because \(.85(.214)>.17(1.068)\). Since \(.214^2/1.83<.22753^2/2.018\) and \((.11275 k+V)^2/k\) increases here, the charge ratio is bounded by
\[
 \frac{8(.85)}{3(2.018)} B^4
 \left[.22753^2 D_*+.181(2(.22753)+.0675)X\right].            \tag{P.6}
\]
Use \(D_*\le.20\) up to \(B=1.072\), and \(D_*\le(19+B)(.26195/B)^2-1\) thereafter. The first bound increases to the endpoint; for the second the derivative after removing the positive front factor and dividing by B is
\[
 .22753^2[(38+3B)(.26195)^2-4B^2]
   +.181(2(.22753)+.0675)[4(.2581)B^2-3(.2591)B],
\]
negative and decreasing from \(1.072\). Both bounds therefore give \(<.01766\), proving (P.2).

