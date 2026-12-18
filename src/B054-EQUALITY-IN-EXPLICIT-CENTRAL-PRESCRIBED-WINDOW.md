# B054. Equality cases in the explicit prescribed central window

This supplements [S98m](S98m-EXPLICIT-CENTRAL-MASS-WINDOW-AND-PRESCRIBED-VALUES.md). Put \(x_*=\exp(-10^{10000})/40000\). For any integer \(N>1+4/(9x_*^2)\) and \(|m-1/2|\le x_*\), every symmetric Gaussian isoperimetric minimizer is a round-cylinder candidate realizing the prescribed value. At exact half only the centered \(N\)-ball and its complement occur. The theorem concerns this explicit but astronomically small window in these explicitly very large dimensions, not the remaining finite dimensions or masses.

Let \(a=\tau_{N-1,N}\le1/2+x_*\) be the upper anchor used in S98m. On \([a,1/2+x_*]\), since \(I_N=I_\infty\), any prescribed minimizer is itself a genuine dimension-free minimizer. The S98l–m equality statement applies, including the two allowed round ranks at \(a\). We do not apply the extra Gaussian line argument anywhere in the remaining fixed-ambient part.

For \(1/2<m<a\), the prescribed value agrees locally with \(j_N\) by S98m. With \(d=N-1,\ r=F_N^{-1}(m)\) and \(b=r-d/r>0\), this has slope \(-b\) and second-order coefficient \(-(1+d/r^2)/P>-2/P\) where \(P=j_N(m)\). The ordinary support variation and convexification [S4/S6 as used in S113](S113-PRESCRIBED-DIMENSION-NINE-PROFILE-AND-EQUALITY.md) therefore yield a convex chamber in the larger-side orientation. At this pressure and mass the exterior hazard is exactly \(j_N(m)/(1-m)\); a lower essential rank gives strictly smaller hazard, and equality in full rank forces the round core by [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md). These implications are independent of N.

At half put \(B=r_N(1/2)-d/r_N(1/2)>0\). The reverse inequality of [B038](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md) and the one-sided derivatives of the now-known profile show the magnitude of every multiplier is exactly \(B\). Orient to \(H-u=B\), write \(U=Eu\). If \(U=0\), then \(u\) is a centered even stability test and \(Lu=2u+B\) gives \(u\equiv0\), which is incompatible with \(Du=H-u|A|^2=B\) on a regular patch. Thus \(U\ne0\).

If \(U>0\), the signed inward sweep lies in the empty sublevel component below \(\rho_N(\sqrt d)\), since its perimeter never exceeds the half value \(j_N(1/2)<\rho_N(\sqrt d)\). The dilation is an upper support inside that component with slope \(B\) and curvature
\[
 -\frac{2+B/U+2\operatorname{Var}(u)/U^2}{P}
 <-\frac{2-B/r_N(1/2)}{P},
\]
the right side being the curvature of the reflected \(N\)-ball branch. As in the signed zero-deficit start in S099 §3 (also used in S111 and S113), this produces a strict component deficit immediately to the right with initial slope zero, contradicting the dimension-uniform S18 comparison. The needed zero-pressure width T35–40 is dimension-uniform: for surface dimension \(d\ge7\) the link bound in T39 makes a choice \(d-3<\beta<\min(\alpha,(d-2)^2/4)\) possible, and both radial negative eigenfunctions survive the origin and infinity cutoffs. Thus the argument at half is not special to any of the already solved smaller dimensions.

It follows that \(U<0\) in this orientation. After complementing, the pressure is negative and the mean support is positive, so S6 gives the convex orientation. Its exterior hazard comparison is sharp and gives only the centered \(N\)-ball, or its complement in the original orientation. Reflection in \(m=1/2\) gives the other side of the interval.

**Scope and checking.** This is an equality-only sharpening of the explicit central-window theorem. The supporting width, convexification and exterior rigidity are the same geometric inputs already checked in B038 and S113; no free-line test is used on fixed-ambient competitors. The extremely small window and huge ambient threshold do not bridge the finite checked phases to a full all-mass result.

**Independent internal review.** Rank re-read B038, S099, S113 and T39, including the strict-initial-slope case before pressure equality and the zero-initial-slope curved component argument. The profile conclusion uses only prescribed-width geometry after contact.
