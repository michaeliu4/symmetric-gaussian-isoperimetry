# B053. Dimension-free sharp half value and nonattainment; eventual prescribed central profiles

**Conclusions.** Independently of the projective-space classification and of the Chen preprint,
\[
 I_\infty(1/2)=1/\sqrt\pi,\qquad I_N(1/2)>1/\sqrt\pi
 \quad\hbox{for every finite }N .
\]
Moreover there exist \(N_0<\infty\) and \(\delta>0\) such that for every prescribed \(N\ge N_0\) and \(|m-1/2|<\delta\), the sharp fixed-ambient perimeter is the finite rank envelope \(J_N(m)\), and every minimizer is one of its round-cylinder candidates (up to rotation, complement as appropriate, and null sets). The dimension threshold and mass window here are non-effective. This does not establish dimension ten or every mass in every prescribed dimension.

## 1. No finite dimension-free half minimizer

Use the internally checked B049/T121 preparation for a genuine finite half winner, and [T127](T127-CONDITIONAL-PAIRED-SCALAR-CALIBRATION.md). The preparation handles the zero-multiplier case through signed width and gives a smooth compact convex essential core with \(H=u-b\), \(0<b<.06454\), and the width input used by T124–126. Its conditions apply to finite attainment of the infimum over dimensions, not to an arbitrary prescribed-dimensional minimizer.

T127 combines three identities or inequalities: weighted normal regression (T126), ordinary even stability, and stationary drift paired with a nonnegative spectral test. The derivative costs cancel. The signed average of the exterior and interior tube formulas then contradicts finite attainment if its one scalar kernel (127.1) is nonnegative on \(s\ge0,0\le\alpha\le1,0<b\le.06454\). The four checked parts cover exactly that domain:
- [R134](R134-LOW-NORM-CALIBRATION.md): \(0\le s\le.8\), all \(\alpha\). It uses the corrected signed normalization and explicitly pays a possibly negative mixed pressure term from the radial reserve.
- [V87](V087-CENTRAL-LOW-ANGLE-CALIBRATION.md): \(.8\le s\le1.2,\ \alpha\le.35\), by an analytic ODE supersolution and scalar signs.
- [S98k](S98k-MIDDLE-ANGLE-AND-FIRST-RIGHT-SHOULDER.md): \(.8\le s\le1.65,\ \alpha\ge.35\), and \(1.2\le s\le1.65,\ \alpha\le.35\), by explicit bounded ODE supersolutions.
- [T128](T128-HIGH-NORM-RATIONAL-CALIBRATION.md): \(s\ge1.65\), all \(\alpha\), by one rational ODE supersolution that works for all pressures, with two angular endpoint inequalities.

The coordinator cold-checked the geometry and the scalar transfer in each range. The exact R134, V87, and S98k author-script replays matched output byte for byte; the T128 residual and transfer tables were independently reconstructed with exact rational arithmetic. The Transport, Stability, and Variations cross-checks are independent of the older S98g–h signed estimate. These are finite polynomial certificates for a continuous scalar calibration, not enumeration of sets, dimensions, or shapes. Sections using the certificates are not claimed to be computation-free.

## 2. Sharp dimension-free value and the prescribed central window

Let \(c=1/\sqrt\pi\). Centered half-mass ball perimeters tend to \(c\) by the chi-density asymptotics (or the rank manuscript). Thus \(I_\infty(1/2)\le c\). By the non-effective finite-witness identity [B037](B037-FINITE-DIMENSION-DETERMINATION.md) or the limit of [B046](B046-FINITE-WITNESS-ALL-PRESCRIBED-DIMENSIONS.md),
\[
 I_\infty(1/2)=\min\{I_M(1/2),J_\infty(1/2)\}.
\]
Here \(I_M(1/2)\) is attained by finite-dimensional Gaussian BV compactness. If \(J_\infty(1/2)<c\), then it too is attained at some finite rank, since the centered balls' candidate values converge to \(c\). Consequently a strict deficit \(I_\infty(1/2)<c\) would have a finite winner, which §1 excludes. This proves the value and strict nonattainment in every finite dimension.

In B046 take its same \(M\); then \(I_M(1/2)>c\). Choose \(N_0\ge M\) with \(J_{N_0}(1/2)<I_M(1/2)\), and by continuity choose \(\delta>0\) such that \(J_{N_0}(m)<I_M(m)\) when \(|m-1/2|<\delta\). Since \(J_N\le J_{N_0}\) for \(N\ge N_0\), B046 gives the claimed exact equality and excludes the bounded-rank nonround branch throughout the window. At exactly half mass the rank ordering selects the centered \(N\)-ball or its complement.

**Scope and provenance.** The all-ambient **infimum** at half and its nonattainment are also stated in [Chen's dimension-free preprint](https://hexagonmath.org/2611.00518v1). The proof here uses a different set of geometric inputs and does not assert historical priority. The present proof has passed internal audits, not external peer review. The remaining prescribed-dimensional gap is an effective dimension/window or an all-mass comparison that bridges the verified central result and the known cylinder phases.
