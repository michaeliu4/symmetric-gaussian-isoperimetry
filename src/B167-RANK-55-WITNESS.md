> **Trace-audit status (2026-12-14):** Only the quarter-pressure part (§1) and its quarter/tangent companions are retained. The higher-chord proof below is superseded. See [B170](B170-CORRECTED-RANK-55-WITNESS.md) for the corrected and independently checked dimension-55 witness.
>
> See `H19-TRACE-ERRATUM.md`. The superseded text below is retained for audit.

# B167. A dimension-55 witness using coupled trace refinement

**Claim.** Every positive maximizing paired-hazard contact in T133 has essential dimension \(n\le55\). This uses B151 and the independently checked quarter/k16 inputs of B165. By B058–B059/T133 and Gaussian free-line padding, any counterexample to the **prescribed-dimensional value** conjecture already appears in ambient 55. It does not prove the value there or classify equality. The two primary changes are a coupled update of the trace bound within each quarter chord, and retaining the true inverse-radius roof at k15.

Suppose \(n\ge56\). R27 gives \(b\le2/\sqrt{57}<.26824\) and B151 gives \(b>.22\). Thus only the quarter chords of B152 and the next two k16, k15 chords of B158 remain, by S98s. Use the same signed exterior comparison as B165, with the following refinements.

## 1. Coupled quarter-chord algebra

Start at \(\bar L=.332676,\bar y=1,N=56\) and apply the B152/S98zzb shifted-cubic argument six times **on the same fixed chord**, using only ceilings previously established on that chord. On each pass set
\[
 B_+=\min\{(2+p_0^2\bar L)/(N+1),p_0^2\bar y\},\qquad
 a_+=\min\{(2/b_0+b_0\bar L)/(N+1),p_0\bar y\},
\]
where \(b_0,p_0\) bracket its pressures. Updating y and L is essential: if the cubic gives \(y<Y,D_*<D_0\), and \(D_*\ge C(r)T\) with \(C(r)\ge f>0\), then \(L<.9241D_0/f\). Round each ceiling upwards to the next \(10^{-10}\) before the next pass.

For the centered variance test use the three simultaneous caps
\[
 n a^2\le
 \min\left\{
 N[(2/b_0+b_0\bar L)/(N+1)]^2,\quad
 1.330+a_+^2,\quad
 a_+\big[(2+p_0^2\bar L)/b_0-a_+\big]
 \right\}.
\]
The first is the B152 trace monotonicity, the second R180, the third \((n+1)ba\le2+b^2 L\) and monotonicity of \(a(c-a)\) up to \(a=c/2\). Use the stronger trace estimate
\[
 \operatorname{tr}C_A/n
 \le\big[\sqrt{(1-b_0^2/2)(N-1)}+p_0\sqrt{2.4}\big]/N .
\]
Indeed \(\operatorname{tr}C_A=(1-B)/a+E\theta\), \((n-1)a^2\ge1-B\), and \(\sqrt{n-1}/n\) decreases for \(n\ge2\). Retain the B164 angular \(j/T\) bounds (the last relaxed to 2.490 as in B165) and the same checked moments. All passes give \(V\le3.64T\).

For the shifted cubic use the improved tangent mean floor
\[
 g=(1+.208b_0^2)/(2+B_++p_0^2\bar L).
\]
It follows from R179/R180's S80 lower bound \(M/b\succeq(I-X S)/(2+X)\) and bound \(S\succeq b^2/(2+X)^2 I\), with \(X=1-Q\le B_++p_0^2\bar L\). Expand \(I-XS=(I-S)+(1-X)S\); since \((1-X)/(2+X)^2>.208\) on this aperture, \(M\succeq gb(I-S)\). No new commutation is assumed. The shifted cubic with this g is otherwise S98zzb §3 and B165 verbatim. The final longest-chord a bound is below .150443 and all are below .160.

### Radius transfer used in the last step

For the first three chords extend R238's transported tangent to \(a\le.160,b\ge.22\). In the factor \(m=1.05\) inequality use \(aw\le.58\) instead of \(.5\); the same polynomial has negative nonconstant coefficients and is positive at .58. For \(aw>.58\), use \(m=2\); then \(w>.58/.160\). Hence when \(w\ge2.5\), in both cases \(X\ge 2m aw\) in R238 notation. If \(w<2.5\) the log loss is at most
\[
 w\,\frac{(1.05(.160))^2\,2.5}{2(1+1.05(.160)2.5)}<.025w .
\]
The new damping rate .195 gives price .137 by R238's rational scalar polynomial, with exact-rational subdivisions. The large-s remainder is less than .137 by the ordinary g/F bounds and the tail check. R241's lower comparison uses unchanged \(p_0\) on the first three boxes, and its explicit larger-\(a\) upper slope bounds are .191, .193, .194. The last two use S98zza with the chordwise a caps, upper slope .235 and .177 radial price. Keep the signed \(-f_1 b_0^2 L/2\) in all rows. The exact ten endpoint quadratics are positive, minimum \(>.00039282\). This stage does not claim that T175 or a quarter-pressure derivative inequality holds.

## 2. k16 and k15 bridges

At k16 the same B165 trace iteration with 57 in place of 59 gives \(y<.567\), then \(T<.086,L<.088\), then \(y<.560,T<.072,L<.074\). Reuse the signed comparison (B.1) with safe \(a<.143,B<.037,V_A<.120,v<.151,j<.330,h<.168\). The associated slope is at most .24; the outer gamma and Jensen checks with .176 radial price are given in the companion. The lower hazard gap exceeds .0479564, the upper is below .0233398; their exact difference exceeds .0246167.

At k15 set \(A=.25807000-3(.26194185)+(.26194185)^2/2\), so B158/R240 give \(X_{\rm ref}=x_{\rm ref}/b<3-b/2+A/b\). On \(b\in[.25910,.26195]\), B119/T134 and the trace inequality give
\[
 L\le(1+.76/b)(X_{\rm ref}-y),\qquad 57y\le 2/b^2+L.
\]
With \(y_0=2/(57b^2)\), this yields
\[
 y\le Y=\frac{N_b}{bD_b},\qquad N_b=2+(b+.76)(3b-b^2/2+A),\quad D_b=58b+.76 .
\]
The exact signs give \(1/2<y_0\le Y\). For \(y\le y_0\), ignore the negative \(L\)-term in the S80 bound on \(V_A\); the remainder increases up to \(y_0\). For \(y\in[y_0,Y]\), insert \(L\ge57(y-y_0)\) to obtain
\(V_A\le1-59b^2y+58b^2y^2\), a convex quadratic. Its value at \(y_0\) agrees with the bound from below; hence it suffices to test \(y_0,Y\). Their negative numerators after clearing denominators are \(3477 b^2-232\) and \(59bN_bD_b-D_b^2-58N_b^2\). The companion uses exact Bernstein signs on the full bracket; the latter minimum coefficient is \(>.0490028\). Thus \(V_A<0\), impossible. This last step uses the actual cylinder tie geometry rather than a bound from a new pressure operator.

This completes the witness reduction. Stability and Rank each independently rederived the coupled mean/rank updates, the exterior bridge estimates and the exact k15 variance reduction, and independently replayed all three companion scripts. Both obtained the reported margins, including the .00039282667 quarter-chord minimum and the .04900284650 k15 cleared margin. The scripts test only the explicit scalar inequalities and directed updates, not potential hypersurfaces.
