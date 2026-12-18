# S111. The prescribed eight-dimensional profile

**Theorem.** For every \(v\in(0,1)\), the infimum of probability-normalized Gaussian perimeter over centrally symmetric sets of mass \(v\) in the prescribed space \(\mathbb R^8\) is
\[
 I_8(v)=\min_{1\le k\le8}j_k(\max\{v,1-v\}).
\]
The winners are exactly the corresponding origin-centered round cylinders, up to orthogonal maps and Gaussian-null changes, with both adjacent ranks at every change of rank. Complement for the opposite mass. At half only the centered eight-ball and its complement minimize. Multiply the profile by \(\sqrt{2\pi}\) for the normalization of the problem record. This statement does not extend the conclusion to prescribed dimension nine.

Let \(m=\max\{v,1-v\}\) and \(a=\tau_{78}\). The value and equality for \(m\ge a\) follow from [S058](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md), [S080](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md), [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md), [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md), [S102](S102-ENTIRE-RANK-FIVE-CYLINDER-ARC-AND-RANK-SIX-ONSET.md), [S107](S107-ENTIRE-RANK-SIX-CYLINDER-ARC-AND-RANK-SEVEN-ONSET.md), and [S110](S110-ENTIRE-RANK-SEVEN-CYLINDER-ARC-AND-RANK-EIGHT-ONSET.md). In particular we now have \(I_8(a)=j_8(a)\). None of the argument below assumes a free Gaussian factor for arbitrary prescribed-eight-dimensional minimizers or the entire dimension-free rank-eight phase.

**Central values.** By [B038](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md) the ratio
\[
 \frac{j_8(m)-I_8(m)}{(1-m)^\pi}
\]
is nonnegative and nondecreasing, so its zero at \(a\) gives every central value \(1/2\le m\le a\). The ordered crossings identify this branch as the lowest allowed round branch there.

The width input here is [T35–40](TRANSPORT-GAUSSIAN-WIDTH-H02.md) and the component argument [S18](STABILITY-COMPONENT-WIDTH-H02.md), exactly as in B038, but there is an important change of regime from S108. For surface dimension \(d=7\), the high-dimensional cone test of T35–40 applies. Indeed the link gives an even compact regular test with negative-angular-potential gain \(\alpha>21/4\) since the supremum is at least \(6\). Replace \(\alpha\) in the radial form by \(21/4<25/4\), making that form larger. The two radial eigenfunctions are \(r^{-3/2}\) and \(r^{-3/2}(r^2-4)\), with eigenvalues \(-5/2,-1/2\); both persist as negative directions after truncation since the inner Dirichlet error is \(O(\epsilon^2)\) and the outer error tends to zero. Thus the cone cannot have even index at most one. One cannot simply use the lower-dimensional supercritical Hardy test here. For regular-set tests the possible exceptional origin and the dimension-at-most-zero singular set off the origin have vanishing Dirichlet cutoff cost by the local area bounds and the capacity argument of T35–40 for width, respectively A2/S4/S6 for isoperimetric minimizers. No global smoothness prior to convex reduction is presumed.

**Central equality.** For \(1/2<m<a\), the exact ball branch gives an ordinary smooth lower contact with pressure \(-b_8(m)<0\) and curvature coefficient \(1+7/r_8(m)^2<2\). The S4/S6 convexity tests therefore apply, and the S10 exterior bound saturates. Equivalently remove any free directions after convexification and use S059: a lower rank has strictly smaller exterior hazard at this pressure and in full rank only the centered ball saturates.

For half mass the two one-sided first variations give \(|\lambda|\le B=b_8(1/2)\), and [B038](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md) gives the reverse inequality. Orient by complementation to \(H-u=B>0\), and put \(U=Eu\) on the regular boundary. The centered dilation test
\[
 2\operatorname{Var}u\le (1-Eq)U^2+BU
\]
excludes \(U=0\), since that would give \(u\equiv0\) and radial scaling on a regular patch contradicts \(H=B>0\). If \(U>0\), the inward signed-distance offsets put this minimizer in the empty component strictly below the zero-pressure width \(C=\rho_8(\sqrt7)>P=j_8(1/2)\). Dilation within this component is a local upper support for its restricted profile with derivative B and second derivative
\[
 -\frac{2+B/U+2\operatorname{Var}(u)/U^2}{P}
 < -\frac{2-B/r_8(1/2)}P
 = \left.\frac{d^2}{dw^2}j_8(1-w)\right|_{w=1/2}.
\]
It follows that the exterior ball profile minus the component profile starts at zero, has nonnegative right derivative and is strictly positive immediately on the right. The zero-initial-gap extension in [S099 §3](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md) applies to the dimension-uniform S18 estimates. This would produce a forbidden strictly sub-width sweepout. Therefore \(U<0\). The complementary chamber has negative pressure and positive mean support, hence is convex by S6. The exterior bound again saturates, proving that complement is the centered eight-ball.

This is an internally checked fixed-dimensional conclusion. It inherits the exact arithmetic comparisons used for S110; the central inheritance argument itself is geometric. It uses neither the projective classification nor a claimed positive-pressure min–max theorem.

**Coordinator cold audit:** the fixed-ambient inheritance at the exact seven/eight tie, surface-dimension-seven cone test (both form directions and cutoff exponent), ordinary smooth central equality and half-mass sign analysis were checked. No input beyond those named above is claimed.
