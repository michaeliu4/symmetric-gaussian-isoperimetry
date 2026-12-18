> **Trace-audit status (2026-12-14):** The k16 trace iteration below must be rechecked with the corrected trace and its moment dependencies; the displayed witness conclusion is not being relied on from this version.
>
> See `H19-TRACE-ERRATUM.md`. The superseded text below is retained for audit.

# B164. An ambient dimension 58 witness on the independent Gaussian route

**Claim.** Combine the pressure-.22 exclusion of B151 with the independently checked contact inputs S98zzl, R247a, S98zzp, S98zzq and the successive tie data B152/B158. Every positive maximizing paired-hazard T133 contact has essential dimension \(n\le58\). Via the same compactness and free-line padding argument B058–B059/T133/B152, any strict failure of the prescribed-dimensional **value** conjecture in any finite dimension would already appear in ambient dimension 58. This is not the proof in dimension 58, not a blanket statement about all candidates in larger dimensions, and not equality classification.

Suppose \(n\ge59\). By R27 \(b\le2/\sqrt{60}<.25910\); by B151 the pressure exceeds .22. By the ordered adjacent-tie reduction (S98s) and B152/B158 only the five quarter chords \(k=17,\ldots,21\) and the short next \(k=16\) chord can be relevant. For smaller \(k\), S98s and B158 give larger pressure; for larger \(k\), the upper pressure is below .22. The following two estimates together exclude \(n\ge59\).

## 1. Five chords through quarter pressure

Use B152's shifted cubic and centered curvature calculation with the **relative** bound \(L/T<.9241\) from R247a, not an upper bound from simply substituting the operator cap. On these chords \(T<.360,\ \mathcal Y<2.4,\ X=1-Q<.066023\), and \(L<.332676\) by S98zzl/B157/B159. S98zzl's normal moment calculation gives \(\operatorname{Var}(s)/b^2\le(.585+.441)^2/2<.527\). On a chord with lower/upper pressures \(b_0,p_0\), S80 bounds \(B\) and \(a\) by
\[
 B_+=(2+p_0^2(.332676))/60,\qquad
 a_+=(2/b_0+b_0(.332676))/60.
\]
In fact \(2/b+b(.332676)\) decreases on this pressure range. Set \(Q_-\) to the larger of .9339 and \(1-B_+-p_0^2(.332676)\). The normalized angular moment is at most \(p_0\sqrt{2.4/Q_-}\). In the (161.2) centered curvature variance estimate of B152 take
\[
 |C_A|^2\le1+1.9p_0^2,\qquad
 m>\sqrt{Q_--.527p_0^2},\qquad
 na^2\le59a_+^2.
\]
The first follows from \(Q\le1-B\), \(B\ge b^2/2\), \(E\theta^2<2.4b^2\), and the last from monotonicity of \(n/(n+1)^2\) above 59. The remaining trace/centering calculations are precisely the \(a\operatorname{tr}C_A\) and \(\operatorname{tr}C_A/n\) comparisons of B152 §1. Validated angular \(j/T\) caps are \(2.400,2.410,2.420,2.434,2.490\) in increasing pressure order, and \(V\le3.65T\) throughout by (161.2). Use \(\lambda=1.004\) as the uniform upper bound on \(\sqrt{.9241/(1-p_0^2)}\).

In B152's paired-square/shifted cubic calculation retain exact \(C(r)\) and \(\widehat P(r)\), and the favorable term \(-f_1 b_0^2 L/2\). The resulting upper bounds on \(a\) are below .146 on all five rows (the largest is below .145498), and the scalar \(D_*\) and y caps come directly from the shifted cubic reproduced in the companion. **No enlarged R238 or R241 tangent is needed**: use only the original S98zza/S98zzb radius substitution and Jensen reverse transfer with \(0\le\nu\le.235\), quadratic remainder .104, and radial cost \(.175H\). This is legitimate at the displayed \(a<.146,p_0\le.24568\): the archived companion explicitly checks the gamma cap, the radius integral bounds in S98zza, \(.138+.252a<.175\), and the curvature-tail coefficient. The lower slope \(f_*\) replaces \(f_1\) after comparing its two linear coefficients at the slope endpoints. The ten final univariate quadratic checks are strictly positive, with the smallest exceeding .00016020. This excludes all five quarter chords at \(n\ge59\).

## 2. Short bridge at the 16/17 chord

Here B158 gives \(b>.25083684\), \(x_{\rm ref}/b>.9658\) and \(b<.254\). Use S98zzp's retained pressure inequality and S98zzq's \(L/T<1.019\). They give \(T<.500,L<.5095\), and together with S80 imply
\[
 y\le\frac{2/b_0^2+L}{60},\quad
 T\le
 \frac{.4[\,2y-1-y(2-y)/16\,]}
      {1-2.198/5.12-1.019(.1398+.064y)}.
\]
For the second comparison apply S98zzp §2, dropping the nonpositive radial square, using \(da^2-1+B\le2y-1-B(2-y-L)\), \(B\ge y/16\), and then \(L\le1.019T\). The denominator is positive; on the relevant positive-T interval the quotient increases in y. The initial \(L\) bound gives \(y<.539\), which gives \(T<.0313,L<.032\), then \(y<.531\) and \(T<.014,L<.015\). The moment bounds \(B<.035,\ a<.135,\ V_A<.062,\ v<.030,\ h=EH/b^2<.041,\ j<.064\) follow by the R162 two-center comparison (use the coarse \(\mu<.511\) of S98zzo) and the same radial identity as in B152.

Use S98zzb (B.1) directly, without the favorable B142 correction. Its slope and tangent estimates extend in this box by the same S98zza checks, with \(p_0=.254, a_+=.135,\,\nu\le.235,\,\beta>.139,\, f_1>.104\), curvature remainder .104 and radial cost \(.175H\). The unchanged Gaussian change of radius also gives \(f_1\le1/(6(1.14)^2)\). Since \(\delta=x_{\rm ref}/b-y>.4348\) and \(\delta<.5\), the lower bound in (B.1) exceeds .05179, whereas its upper bound is below .006126 by the displayed moments. The exact companion gives a gap exceeding .04566. This contradiction is stronger than necessary and avoids transplanting the quarter-pressure pointwise trial to k16.

The scripts check only explicit scalar envelopes and hold any number of admissible shapes, not a graph or surface enumeration. Author exact verification complete; independent cold review requested.
