# T099–100. A fixed-dimensional pressure barrier and a rank-three-only alternative

Reflections and the coordinator independently cold-read the bridge (not a new reproduction of every previously checked rank-three polynomial). [S096](S096-PRESCRIBED-DIMENSION-THREE-PROFILE-AND-EQUALITY.md) remains the already verified main theorem. This alternate route retains the scoped rank-three contact certificates, and does not use S080 or a higher-dimensional minimizer assumption. It does not settle a prescribed dimension larger than three.

## T99. A pressure bridge in any fixed dimension and exclusion of nonconvex high-pressure winners in dimension three

**Status and purpose.** This replaces the use of all effective ranks on the right side of T98. The first part is a one-dimensional comparison principle for an actual fixed-dimensional profile, not a dimension-free infimum. The second part uses only ordinary even stability in dimension three, not a spare Gaussian line or an unconditional representation. The branch proof still needs the rank-three comparison estimates of the other lanes; this is a simplification, not an independent verification of their coefficient certificates.

### 1. A barrier propagated by the nonconvex second derivative

Use any finite ambient N≥3, m≥1/2, P=I_N(m) in probability perimeter. Write b_±(m)=−I'_{N,±}(m), H−u=−b with outward normal, and use the S4–6 regular part and cutoffs, Q, and normalized Gaussian area E. Any selected global minimizer has b∈[b_−,b_+] by first variation. The profile is continuous, strictly concave, symmetric and locally Lipschitz by S10; b_+ is nonnegative and nondecreasing on [1/2,1). Put
    A=P/(1−m),   A_N(b)=ρ_N(R_b)/(1−F_N(R_b)),   R_b−(N−1)/R_b=b,
    w=A_N(b_+)−A.
If w(1/2)≥0, then w≥0 on the whole half-interval, **and A≤A_N(b) for every variational pressure at every m>1/2**, including corners.

To see this, at every point m>1/2 with w<0 no minimizer can be convex, by S10 and the increase of A_N. There b>0 by strict concavity and symmetry. Moreover H₋=(−H)₊ cannot vanish, since H≥0 implies Eu≥b and then convexity by S6. At almost every such m, I_N has a second-order Taylor expansion, with b=b_+ and b_+'=−I_N''. Varying any even compact normal speed f on the smooth boundary and comparing against this expansion gives
    P I_N'' (E f)² ≤ Q(f).
Taking f=η H₋ and using S4's inequality
    Q(η H₋) ≤ −2E η²H₋² + E H₋²|∇η|²
shows b_+'≥2/P by Cauchy. Indeed |H|≤r+b makes the ordinary cutoff enough even at a possible singular origin; the strictly positive mean permits division. There is no need to assume the existence of a twice differentiable lower support on an open interval.

By S10,
    A_N'(b)=A_N(b)(A_N(b)−b)/(1+(N−1)/R_b²),    A'=A(A−b)/P.
Consequently on {w<0}, almost everywhere,
    w'≥[2A_N'(b)−A(A−b)]/P ≥ (A_N(b)+A−b)w/P.
The singular part of the distributional derivative of w is nonnegative, since A is locally absolutely continuous and A_N(b_+) is nondecreasing. On compact subintervals the coefficient on the right is bounded. Thus the right-continuous function w has no downward jumps and its negative part satisfies the corresponding Gronwall inequality. Explicitly, if w(x)<0 let t be the supremum of points at or before x where w≥0. Right continuity and the absence of downward jumps give t<x, w(t)≥0; integration of the displayed inequality on (t,x] after multiplication by the positive integrating factor then gives w(x)≥0, impossible. Taking left limits at m>1/2 proves the assertion for b_− too.

The only half-mass initialization needed is a minimizer with a nonpositive pressure −b and P≤(1/2) A_N(b). In dimension three this follows **without an upper-arc assumption**: use Milman's unconditional reduction, R1 and R111 (or R17–22 with V29 §1) as in T98. The half-mass minimizer has no inactive coordinates or mixed signs by direct strict comparison to j₃(1/2). Orient as a downset. Nonnegative pressure in this orientation gives the centered sphere by T98's last stability argument. But H−u=2/r−r is strictly negative on the half-mass centered sphere, so this case is impossible. Negative pressure gives convexity by S6, and hence the requisite inequality by S10. The variational b lies below b_+(1/2) by the right first variation. This initialization does not require the full half-mass isoperimetric value.

### 2. A signed-radius obstruction

In dimension three, a fixed-ambient minimizing set of mass m>1/2 with pressure −b, b≥.69, is convex up to null sets. Here and in the proof the pressure is the one for that particular minimizer. This does **not** assert convexity for every m>1/2 without the pressure bound.

If not convex its mean support must be strictly negative by S6 and the centered dilation test (at zero mean the latter forces u≡0, inconsistent with Lu=2u−b). Orient instead as its complement K, so
    H=u+b,   U=Eu>0,   T=E xνᵀ,    S=Eννᵀ,   tr S=1,   q=|A_shape|².
Here T is symmetric by Gaussian divergence. By S2, zero eigenvalues split a line; lifting any lower-dimensional competitor shows K is then a minimizing product from dimension at most two, already governed by Milman's planar theorem. At m>1/2 the minimizing side is the convex interior: the strict comparison of the two orientations of each chi branch follows, for instance, by comparing the left and right quantiles of its strictly log-concave right-skewed density (argument below). Hence T has full rank. If T is positive definite then S7 gives the sphere in K orientation and the same strict orientation comparison excludes it. Thus T has both signs. The following argument actually applies whenever T is indefinite and invertible, without a comparison with other profiles.

In a T-eigenbasis write t_i=T_ii and m_i=S_ii. The needed identities are
    t_i²≤ m_i(1−m_i−b t_i),                                           (99.1)
    0≤(3−Eq)t_i²+b t_i(1+2m_i),                                   (99.2)
    Eq≥1+b tr(ST⁻¹S).                                               (99.3)
Indeed Dx_i=−x_i−bν_i gives E x_i²=1−m_i−b t_i and Cauchy gives (99.1). Sum Q of x_iν_j minus its mean over j. Before centering the sum is b t_i, while E L(x_iν_i)=2t_i+b m_i by L(x_iν_i)=2(A_shape)_ii−bν_i² and E A_shape=T+bS. This gives (99.2). The last is the summed S2 odd projection bound. These tests use S6 cutoffs and finite second-weighted curvature moment.

Write z for the sum of magnitudes of negative t_i, and s for the sum of positive t_i. Thus U=s−z>0. Each positive t_i≤1/(2+b), by maximizing m_i(1−m_i−bt_i) in (99.1). Each negative magnitude is at least b/3 by (99.2); there cannot be two since 2b/3>1/(2+b). There is therefore exactly one negative eigenvalue −z. Denote its normal weight by a=m_−.

**Diagonal caution.** Formula (99.3) does not in general equal the scalar diagonal expression in this basis. For a noncommuting S its off-diagonal contribution from a pair (−,i) is S_{−i}²(1/t_i−1/z). This is nonnegative if t_i≤z. To see t_i≤z here, suppose some t_i>z. Then z<1/(2+b)<.372. By (99.2), 1+2a≤3z/b, so a<.309. Use S2's quadratic inequality in each of the two positive directions only:
    Eq≥ E q(ν_1²+ν_2²) ≥ 1−a + b [(1−a)²/s − a(1−a)/z],
since S is positive semidefinite and Σ_{i>0} S_{i−}²≤a(1−a). Consequently
    (2+a)z ≥ b[1+2a−a(1−a)] ≥ b(1+a)
and z≥b/2. To rule out t_i>z completely, retain the positive term as well: z/s≥(b/2)(2+b)/2>.46, giving
    (2+a)z≥ b[1+a+.46(1−a)²].
This contradicts z<1/(2+b) for 0≤a<.309, since the right side is at least .69·1.46>1 and the left side less than 2.309·.372<.86. Hence (99.3) implies the lower bound
    Eq≥1+b[(1−a)²/s−a²/z].

Combining this with (99.2) on the negative direction gives
    2z≥2b−b(1−a)²(1−z/s).
First z≥b/2, then s>z gives 2s> b(1−a)² and rearrangement yields s≥b. As a result 2(b−z)≤s−z, i.e. s+z≥2b. Therefore
    b≤s≤2/(2+b),    b≤√3−1<.733,    U≤2(s−b)<.108,
    E u² ≤ (3U²+bU)/2 <.058
by the centered dilation inequality. The orthogonal involution J=sign(T) now yields, with t=|x|²,
    E(√t−√2)² ≤ E|x−√2 Jν|² = 4−bU−2√2(s+z)<.097.
The equality uses E t=2−bU and E x·Jν=s+z.

This concentration is impossible: integrating the Gaussian surface divergence of [(t−2)/(t+2)]xᵀ gives
    1=E[(t−2)²/(t+2)+(t−2)²/(t+2)²+8u²/(t+2)²+b u(t−2)/(t+2)].
The first two terms together are ≤3(√t−√2)² since (√t+√2)²≤2(t+2). Thus the right side is ≤3·.097+2·.058+.733√.058<.60. The bounded radial multiplier and the finite second moment allow direct cutoffs. This proves the obstruction.

For reference, the orientation comparison for k≥2 follows by comparing the two points l<√(k−1)<r at equal positive density. If y=r/l>1 then lr/(k−1)=2y log y/(y²−1)<1, so the absolute log-slope on the left exceeds that on the right. The mass to the left of l is therefore smaller than the mass to the right of r, by integrating the reciprocals of the absolute log-slopes against density level from zero. It follows that the interior at m>1/2 always costs strictly less than the complement at that mass, also immediate for k=1. Indeed if the lower quantile is already above the mode the claim is immediate; otherwise the reflected right quantile lies beyond the equal-density point.



### Direct derivation of the ordinary pressure cap cited as R27

For a compact convex ordinarily stable core in dimension \(n\ge2\), S80 gives \(T\succeq b(I+2S)/(3-E_\Sigma q)\), hence \((n+2)b\le (3-E_\Sigma q)U\). Also \(E_\Sigma q\ge (U-b)^2/(n-1)\), and \(b\le U\le R\), where \(R-(n-1)/R=b\), by centered dilation and the trace curvature bound. Put \(d=n-1\). The function \(F(u)=3u-u(u-b)^2/d\) increases on \([b,R]\): its derivative decreases there and \(F'(R)=b/R>0\). Consequently \((n+2)b\le F(R)=3R-d/R\), giving \(R^2\le n+1\) and \(b\le 2/\sqrt{n+1}\). This is ordinary fixed-dimension stability only. It also validates the pressure cap on the strict-deficit sequence before any product-stability inference. The later odd assumption enters only through [R070](R070-DUAL-BODY-AND-GAUSSIAN-PRODUCT-STABILITY.md) on the positively curved rank-three contact.

## T100. Application of the pressure bridge to the prescribed three-dimensional profile

**Conditional theorem.** Use ordinary Gaussian probability perimeter. The inputs are Milman's planar theorem and orthant reduction, S1–7 and S10, R1/R111 for the mixed half-mass class, T99, and the internally obtained **rank-three only** comparison estimates specified below (including their stationary and scalar dependencies). In particular no attainment for I∞, pressure cap in arbitrarily large rank, pad-to-a-winner argument, Viana, Chen or all-rank S080 result is needed. This is an alternative, more local dependency chain; the several rank-three scalar inequalities are still substantive inputs. It does not remove these calculations or solve higher ambient dimensions.

Let a=τ₂₃, e=τ₁₂, J=min(j₁,j₂), j=j₃, I=I₃. At m≥a the target is J. We use the familiar chi comparisons, including
    .64621<a<.64622,   .70626<e<.70627,   b₃(a)>.696>.69,
    J(e)<.4598,    J(e)/(1−e)>1.56528>A₃(.78).
For example b₃(a)=R−2/R at R=F₃⁻¹(a)∈(1.80448,1.80451); the weaker inequality >.69 already suffices. The hazard J/(1−m) is strictly increasing, since both constituent hazards are strictly increasing. The endpoint constants and single crossings may be used from S058/G073 and the rank comparisons. Only elementary Gaussian integrals are involved.

Suppose the set of strict deficits against J on [a,1) is nonempty, and take its supremum m*. Then m*>a by continuity. In fact m*<1. Otherwise the hazard A=I/(1−m) diverges along a sequence of deficits approaching one by ordinary Gaussian isoperimetry, whereas T99 forces every variational pressure b to go to infinity and hence all these winners to be convex. No rank can be lost on a strict deficit, by the planar inequality. The convex factor is thus compact of rank three, and the ordinary R27 estimate gives b≤1, a contradiction.

At m* we have I=J. In a neighborhood of m*, T99 gives b≥.69 for every minimizer because
    A(m*)≥J(a)/(1−a)=A₃(b₃(a))>A₃(.69).
Every minimizer there is convex by T99. Along a sequence of strict deficits tending to m* these convex minimizers have full rank and are compact, with smooth boundary by S4. By R27,
    (3−Eq)t_i≥b(1+2m_i),     T=E xνᵀ≽(.69/3)I₃
where I₃ on the right denotes the identity matrix. BV compactness and continuity of the profile give a minimizing limit at m*; it retains this matrix bound since
    P T=∫_E (I₃−xxᵀ)dγ₃
and the integrable Gaussian second moment controls the tails. Thus this limit is full rank, again convex and compact. It is smooth by the convex boundary regularity argument of S4 and positively curved: the least principal curvature is nonnegative and satisfies Dκ_min≤κ_min in the weak sense by concavity and the tensor Simons equation, while at a maximum of the radius both curvatures are ≥1/r>0. The strong minimum principle gives strict positivity. Equivalently one may apply a smooth concave regularization of the least eigenvalue and take the distributional limit. The ordinary stability and stationarity used below hold since the limit is a minimizer. This argument avoids a local quantitative isolation theorem at either cylinder.

Here are the exact contact exclusions for this limiting core.

* For b≥.896 use R27's upper cap 1 and the compact rank-three signed pressure comparison in R061 [.896,.913], R060 [.913,.932], R058 [.932,.95] and R055 [.95,1] in the research archive, since P≤j₂(m*) gives P+b(m*−1/2)≤B₂(b). In sources written for exterior mass m_ext, use −b(m_ext−1/2)=b(m*−1/2); the same stationary inequality applies.
* For .78≤b≤.896, R072 and its continuation R072a give r<4.6. If a<m*<e, comparison to the right-hand branch in the first variation gives b≤b₂(m*), so S066 applies. If m*≥e, the same S066 proof applies directly: its short-support step requires only p=P/m*≤p*(b), automatic as p≤.4598/.70626<.652<.6735≤p*(b). Thus u>1.38, and S066.1 excludes this pressure since P≤j₂(m*). No S056 moment calculation is needed at the upper knot.
* If b<.78, the hazard already forbids m*≥e by S10. At a<m*<e, right-hand first variation again gives b≤b₂(m*). Geometry G073 excludes b≤.712 because its only equality case is at m*=a; Stability S078 excludes .712≤b≤.78.

There is no hidden spare-line minimality premise: G073 and S078 call on the odd form Q₁≥0, supplied intrinsically for compact positively curved rank-three stationary cores by R070 (the dual support form and the mixed-determinant argument on the two-sphere). R070 supplies stability only, which is exactly the assertion needed here. S066 is a radial divergence comparison with the stated support bounds. The other pressure and support results are invoked only as stationary core estimates. For comparison with the internal lane names: archive S078 is Stability S72, R070 is Rank R67, and R072 is Rank R69, with R072a appended there. In particular this does not invoke Stability S78, which concerns higher ranks. Thus no deficit exists on [a,1). The same estimates applied to an arbitrary full-rank winner give only the sphere at a and no other full-rank winner above a: at a the comparison to the immediate right gives b≤b₂(a), and the G073 equality alternative now applies. The remaining lower-rank minimizers there are classified by Milman and the elementary slab/disk crossing.

For [1/2,a] there is an even shorter ending than the T98 tilt. Write D=j−I≥0. By T99 and A₃′≥1/π from S10, for a.e. m>1/2,
    D'=b−b₃ ≥ −π D/(1−m).
Indeed this is trivial for b≥b₃; otherwise use D/(1−m)=A₃(b₃)−A≥A₃(b₃)−A₃(b). Thus D/(1−m)^π is nondecreasing, and D(a)=0 shows D≡0 below a. This proof applies to the value, not just to smooth minimizer branches.

**Optional scope of equality.** At an interior mass strictly between 1/2 and a, S4 applies to every minimizer with lower support j, giving convexity. Equality in S10 forces U=R_b: if U<R_b, then h=U−b<(N−1)/R_b, and the bound for the averaged logarithmic derivative q/(1+t q/h) is strict for all t>0 (including the zero-curvature case). From E|x−Uν|²=2+bU−U²=0 it is the centered ball. At half the unconditional orientation chosen in T99 is convex and has b≤b₃ by the right first variation. S10 and A₃′>0 imply equality and again a ball. Hence any unconditional minimizer at half is a ball or its complement. For an arbitrary centrally symmetric minimizer at half, Milman's orthant argument yields a minimizing unconditional reflection of each of the eight equipartitioned orthants, with zero perimeter on the cutting planes by summing. Two adjacent octants cannot have different choices of ball versus complement: their traces disagree on a positive-measure subset of their common face. All eight therefore have the same choice, giving the same conclusion. This uses the standard BV trace formula, not a blanket assertion that equipartition preserves all symmetries.