# S099. The full prescribed four-dimensional symmetric Gaussian profile

## Statement

In fixed ambient dimension \(4\), for every \(c\in(0,1)\), the symmetric Gaussian perimeter infimum in probability-density units is
\[
 I_4(c)=\min_{1\le k\le4} j_k(\max(c,1-c)),\qquad
 j_k(m)=\rho_k(F_k^{-1}(m)).
\]
The minimizers are exactly the centered round cylinders in the active ranks (or complements for the oppositely oriented mass). The only rank ties in this ambient dimension are 1–2, 2–3 and 3–4, as determined in S058, S080 and S094; the rank-five sphere at the later knot in S098 does not fit in dimension four. At half mass only the centered four-ball and its complement minimize, up to null sets. To use the target's area normalization, multiply by \(\sqrt{2\pi}\). This is a fixed-four-dimensional result, not an assertion for five or more dimensions. The proof is internally audited, not externally refereed.

The values and equality cases for larger mass \(m\ge a=\tau_{45}\) were obtained in [S058](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md), [S080](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md), [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md), and [S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md). The new part uses only the endpoint \(I_4(a)=j_4(a)\) to start the below-knot argument and imports a zero-pressure width, not a positive-pressure min–max theorem.

## 1. Verified width input

Write \(d=3\), \(C=\rho_4(\sqrt3)\). Every continuous path in symmetric Gaussian BV sets, continuous in Gaussian \(L^1\) and from empty to full, has supremum of probability Gaussian perimeter at least \(C\). Use [Transport T35–40](TRANSPORT-GAUSSIAN-WIDTH-H02.md). For the zero-pressure lower bound, the even Allen–Cahn minimax on the Gaussian conformal metric has even index at most one; a radial inner stress test prevents escape. Local integer rectifiability and phase parity are [Li–Parise–Sarnataro, Theorem 3.3 and Remark 3.4](https://arxiv.org/abs/2312.07210). The density cap \(4/e<3/2\) makes multiplicity one and excludes classical junctions. The index bound and [Wickramasekera](https://arxiv.org/abs/0911.4883) give local regularity off the possible exceptional origin, and capacity cutoffs make the mean curvature one-signed. [Zhu, Theorem 0.4](https://arxiv.org/abs/1607.07760) gives cylinders or a minimal cone; parity excludes a plane and the even radial Hardy tests exclude nonflat cones of index at most one. The lowest admissible cylindrical peak is \(C\). The converse recovery from continuous even BV sweeps uses T40's finite symmetric cell interpolation and erasure of the active boxes before refilling; it does not assume equicontinuity of perimeter or no perimeter concentration along the input sweep. T35–40, including this interpolation and the primary local hypotheses, were cold-read independently here. The direct radial-sphere sweep is sufficient for the upper path in T36; no quasi-embedded positive-pressure width realization is needed.

## 2. Below the last transition

Let \(j=j_4\). If the nonnegative gap \(j-I_4\) is positive somewhere on \([1/2,a]\), maximize \((j-I_4)/(.64-m)=k>0\) there. The endpoint equality excludes \(a\). At an interior maximizer, the lower support \(j-k(.64-m)\) has pressure \(-b\) with \(b=b_4(m)-k>0\) (strict concavity and symmetry), and curvature contact coefficient \((P/j)(1+3/r_4^2)<2\). [S096, §§1–3](S096-PRESCRIBED-DIMENSION-THREE-PROFILE-AND-EQUALITY.md) explains the S4/S6/S10 tests; their same compact variation, cutoff and exterior proof applies in dimension four with \(d=3\). In particular, the origin cutoff now has ordinary energy \(O(\varepsilon)\) instead of logarithmic energy, and local almost-minimizer regularity is smooth off the origin. The lower-contact coefficient makes the minimizer convex. The exterior hazard comparison gives
\[
 k(.64-m)=j-P\ge (1-m)(A_4(b_4(m))-A_4(b))
                 \ge(1-m)k/\pi>k(.64-m),
\]
a contradiction. Thus the deficit occurs at half, and the right variation of each complementary orientation yields \(b=|\lambda|\le b_4(1/2)-k\).

Choose the orientation \(H-u=b\ge0\). The half minimizer therefore falls under the [S18 component argument](STABILITY-COMPONENT-WIDTH-H02.md). Its inward offsets connect it to empty strictly below the peak \(C\), since their perimeter is at most \(P\exp(-bs-s^2/2)\). The exact volume-restricted infimum in the empty sublevel component is a local minimizing, concave profile; its strict sublevel component is closed under Gaussian \(L^1\) convergence with a uniform margin by the symmetric grid construction in S18. With \(v_0=1-F_4(\sqrt3)>.5\), put \(D(v)=j_4(1-v)-I_{\rm comp}(v)\) for \(v\in[.5,v_0]\). Its right slope at half is nonnegative. While the restricted profile increases and \(D\ge0\), S18 proves in distributions \(D''\ge-60D-13|D'|\). Write \(s=v-.5\) and use
\[
 z(s)=e^{6.5s}\big(\cos(\sqrt{71}\,s/2)-(13/\sqrt{71})\sin(\sqrt{71}\,s/2)\big).
\]
It is positive and decreasing up to \(s=.08>v_0-.5\); \(W=zD'-Dz'\) has \(W(0+)\ge0\) and \(W'\ge-13|W|\), so \(D/z\) is nondecreasing. A strictly positive deficit therefore persists up to \(v_0\) unless the component profile has already stopped increasing. At \(v_0\), the possible additional rise is at most \(C I_{\rm comp,+}'(v_0)^2/2\), strictly less than the gap there since \(I_{\rm comp,+}'(v_0)\le12D(v_0)\), \(I_{\rm comp,+}'(v_0)\le b_4(1/2)<.26\), and \(6C(.26)<1\). Compactness and continuation of this same component then put full space in the strict sublevel component, contradicting §1. If the profile stops increasing earlier its persistence below \(C\) gives the same contradiction. Thus the half and below-knot values are \(j_4\). The proof does not use the \(n=4\) weighted slicing candidates or Ritoré–Ros.

## 3. Equality in the central part

For \(1/2<m<a\), the smooth lower support is \(j_4\) itself. Ordinary stability makes every minimizer convex and the exterior comparison saturates, forcing \(E_\Sigma H=3/r_4,\ E_\Sigma q=3/r_4^2\), so the shape operator is \(I/r_4\) and the set is the centered ball.

At half the one-sided supports of \(I_4=j_4\) imply \(|\lambda|\le b_4(1/2)\) for every minimizer. Orient to \(H-u=b\ge0\). Pressure zero is impossible: both inward and outward signed-distance paths from the set strictly stay below \(C\) because \(P=j_4(1/2)<C\), contradicting §1. Also \(U=E_\Sigma u\ne0\), since testing \(u-U\) gives \(2\operatorname{Var}(u)\le U^2(1-E_\Sigma q)+bU\); if \(U=0\), \(u=0\) makes the regular boundary locally conical and \(H=b>0\) is incompatible with radial scaling.

Suppose \(U>0\). The inward path again puts the minimizer in the empty component. Its restricted deficit starts at \(D(.5)=0\). If \(b<b_4(1/2)\), its local increasing-mass first variation gives strictly positive \(D\) immediately to the right; \(\lambda=b\) is the derivative of a smooth upper support for the component profile. If \(b=b_4(1/2)\), the dilation upper support is strictly more concave than the exterior ball branch at that point:
\[
 I_{\rm dil}''(.5)
 =-\frac{2+b/U+2\operatorname{Var}(u)/U^2}{j_4(1/2)}
 <-\frac{2-b_4(1/2)/r_4(1/2)}{j_4(1/2)}
 =\left.\frac{d^2}{dv^2}j_4(1-v)\right|_{v=.5}.
\]
It too yields \(D>0\) immediately to the right. S18's Wronskian uses only \(D(.5)\ge0\), \(D'_+(.5)\ge0\), and nonnegativity before its first possible zero. Starting with zero at half causes no issue: \(D/z\) is nondecreasing through any increasing interval and once positive stays positive. If the restricted profile is already nonincreasing the strict component reaches full space directly. The same contradiction as in §2 excludes \(U>0\).

Thus \(U<0\), so the complement has negative pressure and positive mean support. S6 makes it convex. The exterior bound is \(P\le A_4(b)/2\le A_4(b_4(1/2))/2=j_4(1/2)\). Equality and strict increase of \(A_4\) force equality in the exterior bound, hence the complement is the ball. This proves the claimed classification at half without an orthant reduction in dimension four.

**Next dimension.** [S100](S100-PRESCRIBED-DIMENSION-FIVE-PROFILE-AND-EQUALITY.md) now applies the same width argument in fixed dimension five using the exact rank-four/five tie. No conclusion for dimension six follows until its additional gap is resolved.
