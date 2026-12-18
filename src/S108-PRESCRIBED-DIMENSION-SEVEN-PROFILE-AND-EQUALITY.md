# S108. The full prescribed seven-dimensional profile

**Theorem.** For every Gaussian mass \(c\in(0,1)\), the exact Gaussian probability perimeter over centrally symmetric sets in the prescribed ambient \(\mathbb R^7\) is
\[
             I_7(c)=\min_{1\le k\le7} j_k(\max\{c,1-c\}).
\]
The only minimizers are the corresponding centered round cylinders, with both adjacent ranks at each crossing, up to orthogonal transformations and Gaussian-null changes, and complemented at the opposite mass. At half mass only the centered seven-ball and its complement minimize. Multiply by \(\sqrt{2\pi}\) in the normalization of the problem record.

This is an internally checked fixed-dimension theorem. It does not assume that arbitrary prescribed-seven-dimensional minimizers can be extended as minimizing products, does not settle fixed dimension eight or above, and does not use the projective-space classification.

Write \(a=\tau_{67}\). The full rank-six phase [S107](S107-ENTIRE-RANK-SIX-CYLINDER-ARC-AND-RANK-SEVEN-ONSET.md) supplies the crucial exact ball contact \(I_7(a)=j_7(a)\). All larger-mass values and equality cases come from the already proved phases for ranks one through six ([S058](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md), [S080](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md), [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md), [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md), [S102](S102-ENTIRE-RANK-FIVE-CYLINDER-ARC-AND-RANK-SIX-ONSET.md), and S107). For \(1/2\le m\le a\), \(j_7\) is the lowest allowed round branch. By the [ordinary width-to-hazard bridge](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md), the nonnegative ratio \((j_7-I_7)/(1-m)^\pi\) is nondecreasing; its zero at \(a\) therefore gives all these values. T35–40 and S18 apply in dimension seven, including the even cone Hardy test for surface dimension six.

For \(1/2<m<a\), the exact ball curve is a smooth lower contact of curvature coefficient \(1+6/r_7^2<2\). S4/S6 force convexity, and equality in the S10 exterior hazard bound forces the corresponding sphere. At \(a\) use S107's exact equality cases. At half, the exact profile bounds the absolute pressure by \(B=b_7(1/2)>0\), and B038 forces it to equal \(B\). Orient to \(H-u=B\). The centered dilation test excludes \(U=E u=0\), since it would force \(u=0\) and a cone cannot have \(H=B>0\). If \(U>0\), the inward offsets put the minimizer in the empty strict sublevel component below the Gaussian width. The dilation upper support has
\[
    I_{\rm dil}''(1/2)=-\frac{2+B/U+2\operatorname{Var}(u)/U^2}{P}
                 <-\frac{2-B/r_7(1/2)}{P}.
\]
It therefore starts a strictly positive deficit of the component profile from the comparison exterior ball, with the same initial value and first slope. The zero-initial-gap extension of S18 in [S099 §3](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md) then gives the forbidden strict sub-width sweepout. Hence \(U<0\), and complementing makes the minimizing chamber convex by S6. S10 at pressure \(B\) saturates and forces the centered ball. This proves the last equality assertion. None of these central steps requires the entire dimension-free rank-seven phase.
