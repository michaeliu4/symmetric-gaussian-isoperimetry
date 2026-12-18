# G127. A thin effective upper-mass arc and forced full rank

This is a transfer of G122–126 + B055–056 using B038 for the pressure; it does not assume that every actual winner lies in the geometric class.

**Statement.** Suppose an ordinary fixed-dimensional Gaussian-profile minimizer in ambient N has an essential compact smooth convex factor of rank \(n=d+1\ge79\) with outer convention \(H=u-b,\ 0<b\le .06454\) and interior mass
\[
                m=1/2+\Delta,\qquad 0\le\Delta\le10^{-5}/\sqrt d.
\]
Then the factor is round and \(n=N\). A complemented set is covered by applying this statement to the convex side when its mass and sign have the stated orientation. The assumption on the actual rank, orientation and pressure is essential here.

External scalar inputs are the G125 complements B055–056, with their stated reserves: \(W\ge.00002 a^2\) on \(s\ge1.2\) and \(W\ge .0025+.00002a^2\) for \(.8\le s\le1.2,\ \alpha\ge.35\), for \(a=d^{-1/2}\), \(1\le p_*/c_*\le1+.05570a^2\) and the G125 parameter bounds \(x=b/a\in[.3326,.438]\), \(x_*=b_*/a\in[.3326,.3362]\). No dependence \(b\ge b_*\) is needed in these external scalar inequalities: their centered lower bound uses only \(x\ge.3326\). G126 gives the same \(.00002 a^2\) reserve at \(s<.8\) since \(D,D+T/78\) are both \(>.00009/1.13\) there by its final table.

## 1. Shifted target and pressure window

Padding any improvement shows the factor minimizes in its own dimension. Let \(j=\rho_n(r_*),\ r_*=F_n^{-1}(m)\), with \(F_n,\rho_n\) the chi cdf and density. Use \(b_*=r_*-d/r_*,\ s_*=\sqrt d/r_*\), and the **tilted weight**
\[
                        p_*=j+1.5b_*\Delta .
\]
Let \(j_0=\rho_n(r_0)\) at the median \(r_0\). On the entire radius interval \([r_0,r_0+1.8\cdot10^{-5}a]\),
\[
 1/3<r^2-d<1/3+2/[9(d+1)]+.000037<.3362
\]
by the median estimate, since \(r_0 a<1.0022\). The same G125 mode lower bound then gives density at least \(c_*(1+.054a^2)>.56\). This interval contains \(r_*\) by integration. Hence the bounds on \(x_*,s_*\) still hold, and
\[
 1+.054a^2\le p_*/c_*
 \le 1+\left[78(e^{(1/18+1/(162\cdot78))/78}-1)
                      +1.5(.3362)\sqrt\pi\,10^{-5}\right]a^2
 <1+.05570 a^2 .
\]
Here \(j\le j_0\) was used. From B038 §1 and concavity of the fixed-rank profile, \(b\ge b_n(1/2)=r_0-d/r_0\) for every variational pressure at m, so \(x\ge.3326\), not necessarily \(x\ge x_*\). B038 §2 gives a quantitative correction when \(w=b-b_*<0\):
\[
                          j-\mathcal P\ge (1-m)|w|/\pi ,             \tag{127.G}
\]
where \(\mathcal P\) is the actual perimeter. Indeed the profile hazard is at most \(A_n(b)\), and \(A_n'\ge1/\pi\). This use of the hazard bound does not infer \(b\ge b_n(m)\) from a strict deficit.

By T129 §4 and G122's off-half form, the left side of (122.2) multiplied by d is bounded above by
\[
 4d[1-(c_*-1.5b\Delta)/j_0]
 \le .22254+6x\,10^{-5}/c_*<.22276
\]
using the ordinary pressure cap \(x\le2\). G122's two endpoint bounds \(>.22299,.22278\) still exclude \([.438,1.659]\). In G123, replacing .22254 by .22276 gives \(y=(U-b)/\sqrt d>.8448\) by the same estimate and with the [G123 correction](G123-ERRATUM-AND-SHIFTED-CALIBRATION-RESERVES.md) the final quadratic minimum is still \(>.0043\). Thus \(x<.438\). These steps do not require \(\Delta>0\).

## 2. The central one-sided comparison survives

Use G125 with the shifted \(s_*,p_*\) just defined. Along \(\alpha=a,\ s=\sqrt d/R,\ R-d/R=b\), now
\[
 Y=\frac{j+1.5b_*\Delta-1.5 b(F_n(R)-1/2)}{\rho_n(R)} .
\]
Hence the value \(Y^*=1\) and the cancellation \(W_s^*=0\) are unchanged; instead
\[
 W_b^*=\tfrac12 L b_* R'(b_*)+\frac{1.5L\Delta}{j}
                 \ \in\ [.332a+1.5L\Delta/j,\ .35a].
\]
The upper bound uses \(R'(b_*)<.503\). All derivative bounds of G125 remain valid: they use only \(.3326\le x\le.438\), \(a^2\le1/78\), \(.3326\le x_*\le.3362,\ .9978\le s_*\le1\), and the same upper/lower bounds for \(\gamma=p_*/c_*\). In particular the step \(0\le w\le.106a\) in G125 is not used for any coefficient calculation; it enters only when deriving (125.6) from the derivative bounds.

If \(w\ge0\), the extra slope adds \(1.5L\Delta w/j\) to (125.6), and therefore to the lower estimate on \(W\) after its rank correction. This same amount is covered by the external scalar reserves because
\(1.5L\Delta w/j\le1.5(4.033)10^{-5}(.106)a^2/.56<.00002a^2\).
Consequently
\[
 E\sum_i\alpha_i^2W_i\ \ge\ 1.5L\Delta w/j .
\]
On the other hand, the weighted normal bound is
\[
 E\sum_i\alpha_i^2 Y_i\ge(j-1.5\Delta w)/\mathcal P
                        \ge1-1.5\Delta w/j .
\]
It follows that \(E\sum_i\alpha_i^2 S_i\ge0\), which in G121 forces a sphere.

If \(w<0\), integrate the same estimates backwards. The upper bound on \(W_b^*\), \(W_{bb}\ge3.7\) at \(s=s_*\), and \(-.78\le W_{sb}\le0\) give, with \(v=s-s_*\),
\[
 W(s,a,b)\ge .5v_+^2-(.35a+.78v_-)|w|
                   \ge .5v_+^2-.20|w|\qquad(.8\le s\le1.2).
\]
Also \(W_{\alpha b}(s_*,a,b)\le0\): in the last bounds of G125 §6 the shape derivative \(S_{\alpha b}\) is at most \(-1.4\), and \(|\partial_{\alpha b}(Y/\gamma)|<.006\) using the same two-sided entries of §5. Hence \(D(s,b)\ge-.33v_+\). Completion of the same square in (125.7) costs at most \(.33^2 v_+^2/.60<.5v_+^2\); the rank correction thus leaves \(W\ge-.20|w|\) after summation. But by (127.G) the weighted normal bound now gives
\[
 E\sum_i\alpha_i^2 Y_i\ge (j+1.5\Delta |w|)/\mathcal P
             \ge 1+(1-m)|w|/(\pi j)>1+.27|w|.
\]
Thus \(E\sum_i\alpha_i^2 S_i>0\), impossible.

## 3. Why the ambient rank must be full

It suffices to compare the round factors of ranks \(d+1,d+2\), since when \(n<N\) the latter can itself be padded. In G122's notation,
\[
 L_d-L_{d+1}\ge\frac16\sum_{k\ge0}
  [(d+1+2k)^{-2}-(d+2+2k)^{-2}]\ge\frac1{12(d+1)^2}.
\]
Indeed telescope the parity differences from G122: each term for \(L_d\) dominates its \(L_{d+1}\) counterpart, and the displayed difference retains only the first powers. Grouping consecutive positive successive differences of the decreasing convex sequence \(t^{-2}\) proves the last inequality. At the median the losses for rank \(d+1\) are at most \((1/3+2/[9(d+1)])^2/(4d)\), while for rank \(d+2\) they are at least \(1/[36(d+1)]-1/[162(d+1)^2]\). Thus
\[
 \log(j_{d+1}(1/2)/j_{d+2}(1/2))
 \ge\frac1{12(d+1)^2}-\frac{(1/3+2/[9(d+1)])^2}{4d}
       +\frac1{36(d+1)}-\frac1{162(d+1)^2}
 >.009/d^2 .
\]
For the strict inequality multiply by \(d^2\) and bound
\((1/12-1/162)(d/(d+1))^2\) from below at 78, and subtract at most \(1/36+1/27+1/(81\cdot78)\). Hence the actual median perimeter gap is \(>.005/d^2\).

For both ranks D equal to d or \(d+1\), throughout the indicated mass interval the proof in §1 still gives \(1/3<r^2-D<.3362,\ c_*\le j_{D+1}\le c_*(1+.056/D)\): the radius increment is at most \(1.8\cdot10^{-5}/\sqrt d\), and the same .000037 upper bound for its squared-radius effect holds even with \(\sqrt{(d+1)/d}\le\sqrt{79/78}\). At the median,
\[
 b_{d+1}(1/2)-b_{d+2}(1/2)
 \le \frac{1/3+2/[9(d+1)]}{\sqrt d}-\frac{1/3}{\sqrt{d+1+.3362}}
 <.45d^{-3/2}.
\]
Moreover \(b_{D+1}'=(1+D/r^2)/j_{D+1}\) is between \(2/c_*-1/d\) and \(2/c_*\) using those bounds. Thus for all these masses \(b_{d+1}-b_{d+2}<.46d^{-3/2}\). Since \(j'_{D+1}=-b_{D+1}\), the total loss of perimeter gap is below \( .46\cdot10^{-5}/d^2\), so the gap stays positive. This proves \(n=N\) under the hypotheses of the statement. No convexity conclusion for arbitrary minimizers, or pressure bound outside the stipulated regime, is inferred here.

**Review.** Rank independently checked the backward pressure branch, shifted density bounds and median rank separation. The coordinator independently checked the hazard gap, rank-remainder debit and both G123 quadratic inequalities after correction.
