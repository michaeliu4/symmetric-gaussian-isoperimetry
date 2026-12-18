# S100. The full prescribed five-dimensional profile

**Theorem.** For every mass \(c\in(0,1)\), the exact centrally symmetric Gaussian perimeter in the prescribed ambient space \(\mathbb R^5\), in probability-density units, is
\[
 I_5(c)=\min_{1\le k\le5} j_k(\max\{c,1-c\}),\qquad
 j_k(m)=\rho_k(F_k^{-1}(m)).
\]
The minimizers are precisely centered round cylinders in the winning ranks, including both tied ranks at each adjacent crossing, with the applicable complementation for the smaller-side orientation. At half mass only the ball and its complement minimize. In the normalization of the target statement multiply the perimeter by \(\sqrt{2\pi}\).

The entire **dimension-free** rank-five arc is **not** an input and is **not** a conclusion. Nor is any conclusion in prescribed dimension six or higher. This result uses the same independently checked zero-pressure width and component argument as [S099](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md), with \(d=4\) instead of 3. It is internally audited, not externally refereed.

## Proof

Write \(a=\tau_{45}=.60058488662869\ldots\). The rank-four/five tie in [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md) gives \(I_5(a)=j_5(a)\). For \(m\ge a\) all exact values and equality cases in dimension five already follow from the stronger dimension-free comparisons of [S058](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md), [S080](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md), [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md), and S098. The rank-five ball is an admissible competitor at every \(1/2\le m\le a\); the goal there is to prove equality to \(j_5\).

Here are the dimension checks in transferring S099. The squared median of \(\chi_5\) exceeds \(5-2/3>4=d\), so \(r_5(m)^2>d\) throughout the relevant interval and the ball pressure \(b_5(m)=r_5(m)-d/r_5(m)\) is positive. The two-dimensional-surface logarithmic cutoff is not needed: an optional point at the origin in surface dimension four has vanishing capacity by a radial cutoff of energy \(O(\epsilon^2)\). Elsewhere the ordinary almost-minimizer regularity applies, and S4/S6 convexification removes the exceptional origin before the curvature-weighted test. All dilation and exterior-map inequalities here are ordinary fixed-dimensional minimizer tests. Their formulas hold with \(d=4\):
\[
 a_{\rm contact}=(P/j_5)(1+d/r_5^2)<2,\quad
 P\le(1-m)A_5(b),\quad A_5'(b)\ge1/\pi
\]
in the negative-pressure convex case, with equality in the exterior comparison only for the corresponding sphere. The last two statements follow from the curvature trace and Jensen argument in S10, or from [S096, §3](S096-PRESCRIBED-DIMENSION-THREE-PROFILE-AND-EQUALITY.md) replacing each curvature multiplicity 2 by \(d\).

If \(j_5-I_5\) has a positive deficit below \(a\), maximize the quotient \((j_5-I_5)/(.64-m)\) on \([.5,a]\). The denominator is positive and the gap vanishes at \(a\). At an interior maximum the affine lower support has pressure \(b=b_5-k>0\) by symmetry and strict concavity, where \(k>0\) is the maximum quotient. The curvature contact gives convexity, and the same quantitative contradiction as S099 follows:
\[
 k(.64-m)=j_5-P\ge(1-m)k/\pi>k(.64-m).
\]
Thus a strict deficit can only survive at half. Its two one-sided first variations give \(|\lambda|\le b_5(1/2)-k\). Complement to pressure \(H-u=|\lambda|\ge0\). The [S18 component argument](STABILITY-COMPONENT-WIDTH-H02.md) excludes this deficit in dimension five. In detail the version in S099, §2 uses precisely the estimates valid for every \(n\ge3\): \(b_n<.26\), \(v_0-.5<.08\), the stated convex exterior secant bound, the Wronskian comparison, and the strict sublevel continuation. Here \(C=\rho_5(2)\) and \(v_0=1-F_5(2)\); they meet the same inequalities. The required [zero-pressure symmetric Gaussian width](TRANSPORT-GAUSSIAN-WIDTH-H02.md) applies in ambient dimension five, with surface dimension four (the cone Hardy case \(3\le d\le6\), not the high-dimensional cone branch). It is a statement about all even Gaussian \(L^1\)-continuous sweepouts. No assumption of strictly spherical minimizers in dimension five was used to get that width. This proves the value at every mass.

On \((.5,a)\) the now exact profile \(j_5\) gives a smooth lower support with coefficient \(1+d/r^2<2\), and equality in the exterior bound makes every minimizing chamber the ball. At half, the one-sided first variations bound the absolute pressure by \(b_5(1/2)\), and the zero-pressure orientation is impossible by sweeping along both parallel directions below \(C\). Orient to positive pressure \(b\). The centered test rules out \(U=0\). If \(U>0\), the inward parallel sweep puts the set in the empty strict sublevel component. With zero initial gap relative to the exterior-ball profile of that component, its first variation for \(b<b_5(1/2)\), or its strictly lower dilation second derivative for \(b=b_5(1/2)\), gives positive gap immediately to the right. The same verified S099 §3 extension of S18 forbids this by the Wronskian and continuation. Thus \(U<0\); the complement is convex by S6. The exterior inequality at half saturates because \(b\le b_5(1/2)\) and \(P=j_5(1/2)\), hence the complement is the centered ball. This completes all equality cases.

The logical distinction useful in the next dimension is that a **dimension-free rank-\(k\) phase through its lower knot** \(\tau_{k,k+1}\), with the equality information and earlier phases, already supplies the needed endpoint to settle prescribed dimension \(k+1\) by the tilt and width. One need not finish the entire dimension-free rank-\((k+1)\) phase to settle that prescribed dimension. Currently the next unproved endpoint is \(\tau_{56}\); the rank-five phase extends nontrivially below \(\tau_{45}\) but has not yet been completed to that endpoint.
