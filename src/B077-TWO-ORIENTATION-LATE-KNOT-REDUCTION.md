# B077. Audit and two-orientation reduction at late prescribed knots

**New reduction, not an all-dimensional proof.** With the ordinary regularity, cutoff and normal-foot inputs of S6/T31/T114, a positive global B058 maximum in any prescribed ambient dimension \(N\ge11\) must be at a candidate crossing \(k\leftrightarrow k+1\) with
\[
                       9\le k < \min(N,10^{78}).
\]
The decimal cutoff is intentionally coarse. This excludes late **maximizing** crossings, not a claim of individually sharp profile values at all those masses. The inherited dimension-free comparisons cover lower ranks. The dimension-ten result does not imply the 9/10 profile in larger ambient dimension. The core new conclusion is the **upper cutoff** \(k<10^{78}\).

## Why both orientations are now controlled at the upper cutoff

Orient to the smaller side, with \(H=u+b,\ b>0\), using the usual concavity and pressure gate at a maximizing knot. If the smaller-side mean \(U\) vanishes, ordinary centered stability on u and \(\mathcal L u=2u+b\) give \(u=0\), which contradicts the support equation on a regular patch. If \(U>0\), R145 bounds the ambient-to-crossing dimension ratio and R146 rules out this sign for \(k\ge10^{32}\). If \(U<0\), the larger orientation has \(H=u-b,\ Eu>0\); S6 makes it convex, and after removing free axes its essential core is smooth compact. S98x, with no bound required on the effective-rank ratio beyond its derived pressure conditions, rules out a positive maximizing crossing at \(k\ge10^{78}\). No positive-gap case is closed by assigning convexity at a nonsmooth candidate corner alone.

## Checks on the adverse proof

- Reconstructed the S98q warm input with Stability: the inverse angular-frame moment and centering bounds, the corrected tensor's near-rank-one test, the actual planar threshold and BV slicing contradiction, the radial polarization and Hellinger bound. Its older working label is not evidence of a final result; these are the specific warm estimates checked now. The \(2/d\) bound for the mean frame uses \(E x_i^2\le1+b\|x_i\|_2\) after splitting \(d/|x|^2=1+(d/|x|^2-1)\). Neither \(E q^2\) nor a padded stability form enters.
- Cold-checked R146 from the warm input to \(B\le3.3\cdot10^{15}\lambda^2\). The \(25D\) bound uses the actual \(G\le.00003\); the square-root split in the second line allows \(317\lambda^2\), since \(13\lambda\sqrt G+342\lambda^2+12.5D\le46.7D\). The two-piece Gram improvement uses the genuinely squared weights in \(\ell_i^2\); use unaveraged ordered weights in the pointwise rank bound, with common diagonal derivatives within ties a.e. as in T114 when passing to the drift subgradient. Transport independently caught and checked the updated mixed-centering term \(110\lambda^2 B^{1/4}\).
- Independently rebuilt all 26 exact rational coefficients of the radial elementary inequality (146.5), minima .8 and .409665831244. Cold-checked the nonnegative exhaustion remainder, signed dual trace and scalar Taylor parity. In the terminal contradiction \(D_*\ge m^2/d>.14\lambda^2\) uses \(EH\ge0\); the cost \(Z\le43\mathcal H\) uses \(b\le1.01\lambda\) and the resulting bound on \(\lambda^2\). Transport separately passed §§3–5.
- None of this asserts priority or replaces the T114/S6 regularity inputs; it does not claim arbitrary positive-deficit profiles fully solved.
