# S103. The full prescribed six-dimensional profile

**Theorem.** For every Gaussian mass \(c\in(0,1)\), in the prescribed ambient space \(\mathbb R^6\) the exact symmetric Gaussian perimeter in probability units is
\[
             I_6(c)=\min_{1\le k\le6} j_k(\max\{c,1-c\}).
\]
The only minimizers are the corresponding centered round cylinders, with both adjacent ranks at each exact transition, up to rotations and Gaussian null sets, and complemented when necessary for the requested mass. At half mass only the centered six-ball and its complement minimize. The problem record multiplies these probability perimeters by \(\sqrt{2\pi}\).

The theorem is an internally checked fixed-dimension result, not unrestricted dimension-free or externally refereed. In particular the **entire rank-six cylinder phase** is not a premise, nor is it a conclusion. Fixed ambient seven and higher remain open in this proof pipeline.

## Value

Write \(a=\tau_{56}\). [S102](S102-ENTIRE-RANK-FIVE-CYLINDER-ARC-AND-RANK-SIX-ONSET.md) proves \(I_6(a)=j_6(a)\). For \(m\ge a\) the value and equality classification are supplied by [S058](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md), [S080](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md), [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md), [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md), and S102. On \([1/2,a]\) the centered rank-six ball is the best round comparator by the ordered crossings. Apply the [ordinary width-to-hazard bridge B038](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md) at \(a\): since \((j_6-I_6)/(1-m)^\pi\) is nonnegative and nondecreasing, its zero at \(a\) implies it vanishes for all \(1/2\le m\le a\). The pressure barrier needs only ordinary fixed-ambient minimizers. There is no spare-line assumption for them. Alternatively, the verified S099/S100 affine-tilt proof transfers literally with \(d=5\), since \(a<.64\), \(r_6(m)^2>5\) on the interval, and the symmetric width T35–40 applies in this dimension.

## Equality

At masses strictly between half and \(a\) the exact ball curve is a smooth lower contact of curvature coefficient \(1+5/r_6^2<2\). The ordinary S4/S6 contact tests force convexity and S10's saturated exterior hazard forces the centered sphere, as in [S099](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md). At the two ends the preceding equality results cover \(a\) and the same half-mass proof applies as follows.

At half write \(P=j_6(1/2)\), \(B=b_6(1/2)>0\), \(C=\rho_6(\sqrt5)\). Every minimizing set has absolute pressure at most \(B\), by the two one-sided first variations against the now exact profile. B038 gives at least \(B\), so orient the set so \(H-u=B\). The centered dilation stability test excludes zero mean support \(U\): it would force \(u=0\) everywhere on the regular boundary and a radial cone cannot have the constant positive \(H=B\). If \(U>0\), its inward offsets put the set in the empty sublevel component below \(C\). The local dilation perimeter as a mass function has strictly more negative second derivative than the comparison exterior ball, because
\[
 -\frac{2+B/U+2\operatorname{Var}(u)/U^2}{P}
              <-\frac{2-B/R_6}{P},\qquad R_6=F_6^{-1}(1/2).
\]
Their initial values and first derivatives coincide, so the restricted component profile has a strict positive deficit immediately to the right. S18's Wronskian and continuation argument, with initial deficit zero as justified in S099, then contradicts the width. Thus \(U<0\); complementing makes the pressure negative and mean support positive, so the complement is convex by S6. S10's exterior bound at \(B\) is saturated, giving the centered ball. This establishes all equality cases without invoking the projective classification.
