# B178. A dimension-49 witness by retaining the radial intercept

**Claim, internally checked.** On the independent Gaussian route, any strict failure of Barthe's prescribed-dimensional perimeter **value** bound occurs already in ambient dimension 49. This is a witness-dimension reduction, not a proof in dimension 49, an equality classification, or a pressure exclusion for all ranks. It uses the independently checked above-quarter result [R188](R188.md) and the quarter comparison below.

By [B176](B176-DIMENSION-50-WITNESS.md) only \(n=50\) requires an additional exclusion; in particular \(d=49\). R188 rules out \(b>.25\) at this dimension, including the high end that now reaches into the 13/14 chord. B151 still rules out \(b\le.22\). For the five remaining quarter chords use the B176 signed trace-and-tangent proof at \(N=50\), with these replacements.

## 1. Finite-rank angular geometry and one simple regression price

The elementary normalized spectral inequality gives \(\chi\ge1/7\) and the two angular centers at least \(1/7\). Keep the factor .74 (strictly larger than \(36/49\)). By [R269](R269.md), the normalized off-axis third moment is also at least \(1/7\): it has at most 49 entries. Hence the G170 j test can use 1.460 in place of 1.611; in the lower paired square and the ordinary upper paired square use \((3.2,2.079)\) instead of \((3.2,2.198)\). The j/T thresholds stay at their original B174 values. For \(n=50,d=49\), [S98zzv](S98zzv.md) gives \(\lambda_{51}>1.191\) under spare-line stability by the single exact endpoint check \(F(49)+H(49)<15\) at \(\sigma=.191\). Thus use the **simple** inverse/variance bound (174.1), with .191, on all five chords. No S98zzw or W2 cubic-bound extension to n=50 is assumed.

After verifying the j bound at each pass with the old angle ceiling, use [R268](R268.md) to refine \(\mu_+\) in the lower and upper paired squares:
\[
 \mu\le\frac{a_++p_0[1+p_0\sqrt{l j_0}/2]\bar T/(1-B_+)}
                   {\sqrt{1-B_+}[1-p_0^2\bar L/(1-B_+)]}.
\]
Take the minimum with the old upper ceiling. Initialize \(\bar T=.36\) from S98zzl and update it by the current \(D_*/f\) with a directed upward rounding for the next pass, not the same pass. This follows from the exact radial square and a single Jacobi covariance in R268; no circular improvement of \(j_0\) occurs. The trace and shifted cubic, the noncommuting floor \(g\), the three rank caps, the y-dependent B term, all six coupled update steps and the 73 ratio intervals remain as in B176. So do its per-chord \((c,t_0,t)\).

## 2. A uniform tangent with its radial intercept

Use [R187](R187.md) for the upper exterior comparison, with \(a\le.164\) now verified after the trace iteration:
\[
 [D(x)-D(a)]/b\le f_1\Psi+b(.1738L+.1325h)-.049 B^2/b .
\]
The intercept saved is at least \(.049 b_0(1-B_+)/49\), because \(49a^2\ge1-B\) and \(B^2/b=b a^2\). It is inserted once into the constant term of the final signed comparison. Keep the B176 lower exterior comparison: R241 through the first three chords with their same reverse constants, and S98zza on the final two. As in R241 §1 the upper slope needs only the checked explicit formula at \(a=.164\), not a separate \(a\le.160\) assumption. Its first three upper endpoints are .194, .196, .198. On the final two the ordinary gamma check at the actual a ceiling gives upper .254 and the same \(\gamma(A,3)<.5\) tangent guard. The old separate condition \( .138+.252 A<.177\) is not used: R187 supplies its own uniform radial bill.

In the first two chords use the signed diamond S98zzx as in B176, but in the **upper** X.4 pair take \((\omega,c_\omega)=(9,5.562)\) from R269 and \(t_\omega=(3.2/9)t\). Thus its updated paired polynomial is
\[
 \widehat P(r)=\frac43\left[\frac{t_\omega}{2}
  (5.562(1-r^2)+.74p_0 H(r))
 +\ell_{\rm side}\left(\frac{p_0^2}{16t_\omega(2-1.25p_0)}
                          -\frac{b_0^2}{6.4t}\right)
 +\frac{p_0\mu_+\lambda r}{4}\right]
 -\frac{(1-B_+)(1-B_+l)}3 .
\]
Here \(\ell_{\rm side}\) is the lower endpoint if its coefficient is negative, and otherwise the upper endpoint. The \(4D_*/(3\cdot6.4t)\) coefficient is unchanged since \(18t_\omega=6.4t\). This does **not** alter \(C(r)\) in the lower paired bound. On the other three chords use the ordinary reverse paired estimate with the updated finite-rank constant. In all rows check the \(f_1\) coefficient at both T endpoints and both extreme slopes as in B176. The same single favorable \(-f_1 b_0^2 L/2\) term is retained; its net coefficient with .1738 and the radial term has the side specified by the exact sign test, not another credit.

The exact companion checks all 365 prescribed chord/ratio pairs with directed rational arithmetic. The respective minimum final margins exceed \(.00143069,.00363093,.00937165,.01324557,.02112875\). These signs exclude n=50 on all the remaining quarter chords. Together with checked R188, the usual free-line padding gives the dimension-49 witness. The proof uses no mixed-support derivative claim and does not prove the quarter-pressure exclusion for any other dimension. Stability independently cold-checked the integrated proof and replayed the quarter signs; the separate R188 high-pressure proof was independently checked by Stability and Reflections.

Stability's independent replay also required positivity of the forward quadratic, the reverse coefficients, and the actual radius-gap checks before completing the endpoint signs. It reproduced the minimum .001430699518265154. No external referee review or novelty priority is claimed.
