# S113. The prescribed nine-dimensional profile

**Theorem.** For every \(v\in(0,1)\), the infimum of probability-normalized Gaussian perimeter among centrally symmetric sets of mass \(v\) in the prescribed space \(\mathbb R^9\) equals
\[
 I_9(v)=\min_{1\le k\le9} j_k(\max\{v,1-v\}).
\]
All attaining sets are exactly the corresponding centered round cylinders, up to orthogonal maps, complementation for the other mass, and Gaussian-null changes. At each adjacent switch both listed ranks attain. At half mass only the centered nine-ball and its complement attain. Multiply by \(\sqrt{2\pi}\) for the problem record's convention. The result does not determine the prescribed profile in dimension ten.

Put \(m=\max\{v,1-v\}\) and \(a=\tau_{89}\). For \(m\ge a\) the value and all equality cases follow from the verified cylinder phases through [S112](S112-ENTIRE-RANK-EIGHT-CYLINDER-ARC-AND-RANK-NINE-ONSET.md), including its exact lower-knot tie. In particular \(I_9(a)=j_9(a)\). The rest of the argument uses **ordinary fixed-ambient stability** only. It does not add a free line to an arbitrary prescribed-nine-dimensional minimizer.

**Central values.** By [B038](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md),
\[
  \frac{j_9(m)-I_9(m)}{(1-m)^\pi}
\]
is nonnegative and nondecreasing. Its zero at \(a\) gives every value \(1/2\le m\le a\). Ordered scalar crossings put the nine-ball first among allowable round cylinders on that interval.

For clarity, the zero-pressure width input [T35–40](TRANSPORT-GAUSSIAN-WIDTH-H02.md), used in B038 and the [component argument S18](STABILITY-COMPONENT-WIDTH-H02.md), is in its two-mode cone regime here. In surface dimension \(d=8\), the link gives a compact even angular test with gain \(\alpha>27/4\) (the supremum is at least \(d-1=7\)). Replace \(\alpha\) by \(27/4<9\), enlarging the radial quadratic form. The model eigenfunctions \(r^{-3/2}\) and \(r^{-3/2}(r^2-5)\) still have eigenvalues \(-5/2,-1/2\), by differentiation in T39's radial form. Both survive cutoffs; the inner energy error is \(O(\epsilon^3)\) and the outer one tends to zero. Hence that cone cannot have even index at most one. The local area/capacity inputs allow cutting away both the origin and any singular set off it, whose dimension is at most \(d-7=1\). This is not the low-dimensional supercritical Hardy argument and does not presume smoothness of the full minimizer before convexification.

**Central equality.** On \(1/2<m<a\), the ball is a smooth lower support with \(-b_9(m)<0\) and coefficient \(1+8/r_9(m)^2<2\). The ordinary tests S4/S6 give convexity. Exterior rigidity S10/S059 then enforces the ball: any smaller essential rank gives a strictly smaller exterior hazard at this same pressure, and in full rank equality requires the round core.

At half mass complementary first variations give \(|\lambda|\le B=b_9(1/2)\), with reverse inequality by B038. Orient so \(H-u=B>0\); write \(U=Eu\). The centered dilation inequality \(2\operatorname{Var}u\le(1-Eq)U^2+BU\) excludes \(U=0\), as \(u\equiv0\) with \(H=B>0\) contradicts radial scaling on a regular patch. If \(U>0\), the inward signed-distance sweep places the chamber in the empty sublevel component below the zero-pressure width \(\rho_9(\sqrt8)>P=j_9(1/2)\). Dilation is then an upper support inside that component with first derivative \(B\) and second derivative
\[
 -\frac{2+B/U+2\operatorname{Var}(u)/U^2}{P}
 < -\frac{2-B/r_9(1/2)}P
 =\left.\frac{d^2}{dw^2}j_9(1-w)\right|_{w=1/2}.
\]
Exactly as in [S099 §3](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md) and [S111](S111-PRESCRIBED-DIMENSION-EIGHT-PROFILE-AND-EQUALITY.md), this gives a strictly positive right-side component deficit from zero initial deficit and contradicts the dimension-uniform S18 width comparison. Therefore \(U<0\): the complement has negative pressure and positive support mean, so is convex by S6. Its exterior comparison is again tight, giving the centered nine-ball.

The dependent exact comparisons for S112 are finite scalar certificates, not an enumeration of possible surfaces. The fixed-ambient inheritance and rigidity are geometric; no projective isoperimetric classification or positive-pressure min–max theorem is used.


**Independent campaign verification.** Transport and Stability cold-read the nine-dimensional proof, including the (d=8) cone form and cutoff exponent, ordinary fixed-ambient central inheritance, and the signed half rigidity. This is an internal proof audit, not external refereeing or a claim of priority.
