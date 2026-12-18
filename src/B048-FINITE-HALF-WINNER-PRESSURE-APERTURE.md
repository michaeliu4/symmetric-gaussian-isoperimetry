# B048. Effective low-pressure aperture for the hypothetical finite half winner

**Result.** If \(I_\infty(1/2)\) is attained by a finite centrally symmetric Gaussian chamber, its convex essential core (orienting to the favorable chamber) must have rank **at least 28** and pressure **\(0<b<0.079725\)**. This is a necessary condition for dimension-free half attainment, not a bound on the rank or pressure of arbitrary prescribed-ambient half minimizers. It does not rule out the remaining cores.

Use probability-normalized perimeter and \(I=I_\infty\), \(c=\pi^{-1/2}\), \(I(1/2)\le c\). The exact adjacent knot \(a=\tau_{78}\) has \(I(a)=j_8(a)=p\) by [S110](S110-ENTIRE-RANK-SEVEN-CYLINDER-ARC-AND-RANK-EIGHT-ONSET.md). Put \(D=a-\tfrac12\), \(T=\tau_{89}-\tfrac12<D\). The comparison at \(T\) below uses only the algebraic crossing of the Gaussian rank-eight and rank-nine candidate curves, not the yet-unproved optimality of either there. All masses are in the larger-side convention.

## 1. Two curvature floors for the true profile

For \(0<t<D\), any actual dimension-free winner at \(m=\tfrac12+t\) is an even stable compact convex core of some rank \(r\), by [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md). If \(r\le7\), padding it into prescribed dimension seven would give
\(j_7(m)=I_7(m)\le I(m)\le j_8(m)<j_7(m)\)
by [S108](S108-PRESCRIBED-DIMENSION-SEVEN-PROFILE-AND-EQUALITY.md) and the ordered candidate curves. Thus \(r\ge8\). Likewise [S111](S111-PRESCRIBED-DIMENSION-EIGHT-PROFILE-AND-EQUALITY.md) and the rank-eight/nine crossing show \(r\ge9\) when \(t<T\), using \(j_9(m)<j_8(m)=I_8(m)\) there.

Let \(u=x\cdot\nu\), \(U=Eu\). Stationarity \(H-u=-b\) with pressure \(b>0\) gives \(L u=2u-b\). Use the even normal deformation \(u/U\) (average speed one) to form a second-order upper support to \(I\) from this real minimizer. Its multiplier is \(-b\), and its second derivative in volume is
\[
 \frac{Q(u/U)}{I(m)}
 =\frac{-2[1+\operatorname{Var}(u)/U^2]+b/U}{I(m)}
 \le -\frac{2-3/(r+2)}{c}.
\]
Here \(b/U\le(3-Eq)/(r+2)\) by the ordinary R27 trace argument. No differentiability of the true profile and no prescribed rank for a volume-varying competitor are required. Define \(\kappa_r=(2-3/(r+2))/c\) and take \(\kappa(t)=\kappa_9\) for \(0<t<T\), \(\kappa_8\) for \(T<t<D\). The function
\[
 I(\tfrac12+t)+\int_0^t(t-s)\kappa(s)\,ds
\]
is concave on \([0,D]\). On each step use the chord test: a continuous function having a touching smooth upper support of strictly negative curvature at every interior point cannot lie below a chord. Relax the required curvature by an arbitrarily small positive constant and pass to the limit. At the break its slope cannot jump up, by original concavity of \(I\) and continuity of the added first derivative.

A finite half winner has nonzero multiplier (if \(b=0\), the signed-distance sweep stays at perimeter at most \(c\) below the prescribed width). Orient it so the multiplier is \(-b\); upper support gives a supergradient \(-b\) at half. Its free-line test is legitimate as a true dimension-free winner, so [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md)'s \(u(z^2-1)\) and S6 prove convexity in this orientation. From the supporting slope at zero of the curved profile,
\[
 b\le B_0:=
 \frac{c-p}{D}-\frac{\kappa_8 D}{2}
          -(\kappa_9-\kappa_8)(T-T^2/(2D))<0.080863.                \tag{48.1}
\]

## 2. One short-interval bootstrap

At any \(t\in(0,T)\), \(-b(t)\) from any winner is a supergradient of \(I\) at \(\frac12+t\). Its upper support, the integrated curvature cost from \(t\) to \(D\), and \(I(\frac12+t)\le c-\kappa_9 t^2/2\) (use symmetry's zero supergradient at half) give
\[
 b(t)\le \frac{B_0 D}{D-t}+\kappa_9 t.
\]
For \(0<t\le0.007\) this is less than \(0.110705\). Indeed the displayed upper bound grows when \(B_0\) is replaced by its positive rational enclosure, and the resulting function is increasing in \(t\).

For any smooth compact convex core of rank \(r\ge3\), Gaussian signed-distance sweeping from the empty chamber to all of its space has maximal normal-map perimeter at most \(P e^{b^2/2}\): the Jacobian factor \(\prod_i(1+s\kappa_i)_+ e^{-s\kappa_i}\le1\) at the nearest foot and stationarity give \(P_s\le P e^{-bs-s^2/2}\) in either signed direction. [T35–36](TRANSPORT-GAUSSIAN-WIDTH-H02.md) therefore gives
\[
 b\ \ge\ \sqrt{2\log(p_r/c)},\qquad
 p_r=\rho_r(\sqrt{r-1}),                                           \tag{48.2}
\]
when \(P\le c\), including the current cores. The modal density \(p_r\) decreases strictly with r (see [V044](V044-UNIFORM-SMALL-PRESSURE-ALL-RANKS.md)). Rank 14 has width bound \(>0.11314\). Thus all winners on \(0<t\le.007\) have rank at least 15. Use \(\kappa_{15}\) instead of \(\kappa_9\) on this one subinterval in (48.1). It subtracts \((\kappa_{15}-\kappa_9)(.007-(.007)^2/(2D))\) and gives \(b<0.079725\). The width bound for rank 27 exceeds \(0.08005\), so (48.2) excludes every rank up to 27 (ranks 1 and 2 already have prescribed half values above \(c\)). No upper bound on the remaining half rank is claimed here beyond the non-effective uniform conclusion available from B046.

The accompanying [exact replay](B048-half-pressure-bounds.py) uses rational endpoint enclosures from V074/G101 and V077/R121, verifies the pressure arithmetic, and compares modal densities by elementary exponential bounds; it does not search over shapes. The conceptual gain is the integrated support-dilation curvature and one width-based feedback step. This estimate by itself does not supply a usable explicit threshold for the non-effective R125 comparison.

**Internal review.** Transport cold-read the second-variation curvature and step-concavity argument, both padding exclusions, width orientation, bootstrap, and numerical targets. The coordinator reproduced the enclosed arithmetic by exact rational operations.
