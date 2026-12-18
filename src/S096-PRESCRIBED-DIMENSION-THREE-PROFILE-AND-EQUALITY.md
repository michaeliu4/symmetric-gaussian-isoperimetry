# S096. The full prescribed three-dimensional symmetric Gaussian profile

## Result and dependency scope

Let \(m=\max\{c,1-c\}\), \(F_k\) and \(\rho_k\) be the chi distribution and density with \(k\) degrees of freedom, and \(j_k(m)=\rho_k(F_k^{-1}(m))\). In fixed ambient dimension \(3\) the perimeter infimum, in probability density units, is
\[
       I_3(c)=\min_{1\le k\le 3}j_k(m).
\]
Orient the partition toward its larger side. Up to null sets and rotations, the minimizers are exactly the corresponding centered slabs, disk cylinders, or balls. The only rank ties are slab/disk at \(m=\tau_{12}\simeq .706261\) and disk/ball at \(m=\tau_{23}\simeq .646213726672\). At half mass the ball and its complement both minimize and there are no other minimizers. To obtain the perimeter normalization in the lab's target statement, multiply the displayed value by \(\sqrt{2\pi}\).

For \(m\ge \tau_{23}\), including the transition classifications, use the earlier [S058 slab](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md) and [S080 disk](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md) theorems. They are separate internal results, not re-proved here. Their endpoint \(I_3(\tau_{23})=j_3(\tau_{23})\) suffices below. The extension down to half uses the T98 affine tilt of S10, S4/S6 convexification, the [R111 mixed-coordinate lemma](R111-MIXED-HALF-MASS-IN-DIMENSION-THREE.md), and the [R112 sign reduction and vertex audit](R112-THREE-DIMENSIONAL-SIGN-AND-VERTEX-AUDIT.md). It uses neither a value of the dimension-free profile near half mass, nor the \(\chi_3\) dimension-free branch S094, nor the real-projective classification. Its one-variable estimates are explicit rational-slack inequalities, also independently replayed [here](R111-scalar-replay.py). The result is internally audited, not externally refereed. No priority claim and no conclusion in fixed dimension four or higher follow from this theorem.

## 1. Stability and cutoff conventions

Work in probability density units. For any centrally symmetric minimizer let \(\Sigma\) be the regular boundary, \(A=d\nu\) with outward unit normal \(\nu\), \(H=\operatorname{tr}A\), \(u=x\cdot\nu\), \(q=|A|^2\), \(D=\Delta_\Sigma-x^\top\cdot\nabla_\Sigma\), and \(L=D+1+q\). Write \(E_\Sigma\) for average under Gaussian boundary area. First variation gives \(H-u=\lambda\); second variation gives
\[
    Q(f)=E_\Sigma(|\nabla f|^2-(1+q)f^2)\ge0
\]
for smooth compact even mean-zero speeds. The standard identities in this sign convention are \(D\nu=-q\nu,\ (D+1)x=-\lambda\nu,\ Lu=2u+\lambda,\ LH=2H+\lambda q,\ LA=2A+\lambda A^2\). See Heilman, [arXiv:2204.12003, §§4–6](https://arxiv.org/abs/2204.12003), and the [S4–S9 note](STABILITY-S4-S9-CONTACT-STRUCTURE.md). No stability under deformations needing a spare ambient direction is taken here.

Minimizers exist by Gaussian tightness and local BV compactness. In dimension three symmetry does not impede the usual local almost-minimizer regularity off the origin: copy each local competitor into its disjoint reflected ball and restore volume with an even smooth fixed bump elsewhere. The decreased perimeter away from that bump is bounded by a constant times the changed volume. Allowing a possible exceptional origin is harmless. Symmetric removal of the set in a small ball and a fixed exterior volume correction give boundary area \(O(r^2)\) in \(B_r\). Thus logarithmic annular cutoffs across the origin tend to one with Dirichlet cost \(O(1/|\log\varepsilon|)\). At infinity a symmetric truncation and compact volume correction bound the Gaussian boundary area outside \(B_R\) by a constant times Gaussian spherical area plus the Gaussian tail volume, for a.e. large \(R\). This gives all Gaussian polynomial area moments; ordinary doubling-radius cutoffs then have vanishing polynomially weighted energy.

The tests below involving \(u\) are justified before using any weighted cutoffs at the origin. For an even compact cutoff \(\theta\), use stability on \(\theta-E_\Sigma(\theta)\zeta\) for a fixed smooth unit-mean even bump \(\zeta\). Integration by parts in the cross term against \(L\zeta\) bounds \(E_\Sigma(q\theta^2)\) by \(E_\Sigma|\nabla\theta|^2+C(E_\Sigma|\theta|)^2+C(E_\Sigma{\bf1}_{\mathrm{supp}\zeta}|\theta|)^2\). Apply this with \(\theta=(1+|x|^2)^{1/2}\) times the preceding cutoffs. Fatou gives \(E_\Sigma((1+|x|^2)q)<\infty\). Since \(\nabla u=A x^\top\), \(u\) is thus approximable in \(Q\)-energy by its compact cutoffs. Cutoff means are corrected with \(\zeta\). When testing products of an odd function with \(\nu_i\) below, sum the component quadratic forms pointwise before taking limits.

If the profile has a smooth lower support \(\psi\) at mass \(m\), the variation of \(P-\psi(\gamma)\) gives \(\lambda=\psi'(m)\) and \(Q(f)\ge -a(E_\Sigma f)^2\) for all compact even \(f\), with \(a=-P\psi''(m)\). The symmetric profile is continuous on \((0,1)\): BV yields lower semicontinuity and a compact volume deformation gives a smooth local upper support at every mass. Using an even compact cutoff approximating 1 gives such a support with strictly negative second derivative, since \(Q(\eta)\le E_\Sigma(|\nabla\eta|^2-\eta^2)<0\). Consequently \(I_3\) is strictly concave: a minimum relative to a chord at an interior point, whether below it or equal to it, contradicts a strictly concave local upper support there. Symmetry implies every differentiable lower support at \(m>1/2\) has strictly negative derivative.

## 2. Convexification on the negative-pressure side

Suppose \(\lambda=-b<0\). Either of these two conditions implies convexity:
1. a smooth lower contact with \(a<2\); or
2. \(U=E_\Sigma u>0\).

For (1), test with cutoffs \(g=\eta(-H)_+\). The truncated identity from \(LH=2H-bq\) gives \(Q(g)+2E_\Sigma g^2\le E_\Sigma[(-H)_+^2|\nabla\eta|^2]\). This error tends to zero, as \(|H|\le |x|+b\), so Cauchy and \(a<2\) give \(H\ge0\). In (2), for any compact even \(g\) with mean \(v\), the identity \(Lu=2u-b\) gives
\[
  Q(g-vu/U) = Q(g)+2E_\Sigma g^2-2E_\Sigma(g-vu/U)^2-bv^2/U .
\]
Using the same cutoff argument and stability gives \(H\ge0\) as well. Hence \(u\ge b\) and the perimeter support misses \(B_b\); no exceptional origin remains.

For the curvature step put \(A_-=\min(A,0)\) as the metric projection onto the cone of nonpositive symmetric tensors and \(f=|A_-|\). The projection inequality \(\langle\nabla A,\nabla A_-\rangle\ge|\nabla A_-|^2\ge|\nabla f|^2\) and \(\langle\nabla A,A_-\rangle=f\nabla f\) convert \(LA=2A-bA^2\) into \(Q(\eta f)+2E_\Sigma(\eta f)^2\le E_\Sigma(f^2|\nabla\eta|^2)\). The error now vanishes by \(E_\Sigma q<\infty\) and the outer cutoffs, so the same inequalities show \(A\ge0\) everywhere. Equivalently, the extra nonnegative term \(bE_\Sigma[\eta^2\operatorname{tr}(-A_-)^3]\) may be retained.

For completeness the geometric upgrade is global: \(u\ge b\) gives \((x-z)\cdot D{\bf1}_E\le0\) for every \(z\in B_b\), so radial BV slicing makes the set star-shaped from every such \(z\), in the representative of density-one points. This gives the inclusions \(t x+(1-t)B_b\subset E\) for \(x\in E,\ 0<t<1\), making the representative open by approximation near \(x/t\). Its gauge is \(1/b\)-Lipschitz (the same inclusions give \(p(x+y)\le p(x)+|y|/b\)), smooth on \(\{p>0\}\) by radial transversality, and its Hessian there is positive semidefinite since its tangent restriction on the unit level is \(|\nabla p|A\) and its radial component is zero by homogeneity. Along any line the intervals of positivity are convex and can paste across zeros with nondecreasing one-sided slopes. Thus the gauge and set are convex. Unbounded centrally symmetric convex sets have a line of invariance: take a limiting direction of a divergent sequence, obtain both rays by convexity and symmetry, then translate each point by taking limits of convex combinations. There is no loss in allowing this splitting in the next exterior formula.

## 3. A sharp exterior comparison in the prescribed dimension

For a convex stable minimizer with pressure \(-b<0\), let \(r_b-2/r_b=b\), \(h=E_\Sigma H=U-b\), and \(Q_0=E_\Sigma q\). Stability of \(u-U\) gives \(Q_0\le1-b/U\). Combining this with \(h^2\le2Q_0\) gives \(U\le r_b\), also when \(h=0\) in which case \(U=b\). The exterior normal map of a smooth convex set, including possible split factors, has exact weighted Jacobian
\[
e^{-bt-t^2/2}\exp\left(\sum_{i=1}^2 [\log(1+t\kappa_i)-t\kappa_i]\right).
\]
For \(t>0\), Jensen using the nonnegative probability weights \(\kappa_i\,d\mu/h\) and concavity of \(s/(1+ts)\) yields \(E_\Sigma\sum_i \kappa_i^2/(1+t\kappa_i)\le Q_0/(1+tQ_0/h)\), with zero interpreted at \(h=0\). The right side is increasing in both \(Q_0\) and \(h\), hence at most \(2/[r_b^2(1+t/r_b)]\). Integrate with factor \(-t\), then use Jensen for the exponential. This proves
\[
 \frac{1-m}{P}\ge L_3(b)=\int_0^\infty(1+t/r_b)^2 e^{-r_b t-t^2/2}\,dt
                        =\frac{1-F_3(r_b)}{\rho_3(r_b)} .
\]
Put \(A_3=1/L_3\). Differentiating the quotient gives \(A_3'(b)=(1-bL_3)/[(1+2/r_b^2)L_3^2]\). The integral \(L_3\le M(b)=\int_0^\infty e^{-bt-t^2/2}dt\), and squaring \(M\) and using polar coordinates in a quadrant gives \(M^2\le(\pi/2)(1-bM)\). Thus \(A_3'\ge1/\pi\). Equality in the exterior comparison forces \(Q_0=2/r_b^2,\ h=2/r_b\) by strict increase in both arguments for \(t>0\); \(h=0\) or \(Q_0=0\) would give a strict integrand gap. Both \(E_\Sigma H^2-h^2\) and \(E_\Sigma(2q-H^2)\) must then vanish, so \(A=(1/r_b)I\), \(H=2/r_b\), and stationarity gives \(u=r_b\). The set is the centered ball.

## 4. From the exact disk knot to half mass

Write \(a_*=\tau_{23}\), \(j=j_3\), \(r=F_3^{-1}(m)\), \(b_3=r-2/r>0\) on \([1/2,a_*]\) (the median \(1.53817<r(1/2)<1.53818\) exceeds \(\sqrt2\)). Suppose the maximum \(k\) of \((j-I_3)/(.65-m)\) there is positive. It occurs at \(m<a_*\) because the endpoint is exact by S080. At an interior maximum the lower support \(j-k(.65-m)\) has derivative \(-b_3+k<0\) and coefficient \(-Pj''=(P/j)(1+2/r^2)<2\), so §2 gives convexity with \(b=b_3-k\). At half take any minimizer; the one-sided derivatives of deformations of both it and its complement imply \(|\lambda|\le b_3-k\). In any of these situations if the minimizer is convex with pressure \(-b<0\), then §3 gives
\[
 k(.65-m)=j-P\ge (1-m)\big(A_3(b_3)-A_3(b)\big)
                 \ge (1-m)k/\pi>k(.65-m).
\]
The last inequality is \((.65-m)/(1-m)\le .30<1/\pi\). Thus the only open case of the tilt is a half-mass minimizer.

Select an unconditional half-mass minimizer by [Milman, Lemmas 2.1 and 2.3](https://arxiv.org/html/2611.12456v1#S2). By [Barchiesi–Cagnetti–Julin, Theorem 2 and Lemma 8](https://arxiv.org/html/2610.15133v1) and the cutoff details in R112, it is monotone in each absolute coordinate, with a direction splitting if its normal component is identically zero. A split minimizer would violate the planar sharp inequality and the ball competitor (the best planar half perimeter exceeds .588). Mixed signs contradict \(P\ge.578875>j_3(1/2)\) by R111. In the remaining all-same case, orient by complementation to obtain a coordinate down-set. Then \(T=E_\Sigma[x\nu^\top]\) and \(S=E_\Sigma[\nu\nu^\top]\) are diagonal, \(T>0\) since \(x_i\nu_i\ge0\) and every direction is active, and \(U=\operatorname{tr}T>0\). If \(\lambda<0\), §2 gives convexity, as required.

If instead \(\lambda=b\ge0\), the odd vector \(g=\nu-ST^{-1}x\) obeys \(E_\Sigma[g\nu^\top]=0\). Sum even stability for the products \(g_i\nu_j\) over both indices. The pointwise cancellation of \(q\) and the derivative cross terms, followed by \((D+1)x=-b\nu\), gives
\[
 0\le E_\Sigma(|\nabla g|^2-|g|^2)=Q_0-1-b\,\mathrm{tr}(ST^{-1}S).
\]
The trace is at least \(1/U\) by Frobenius Cauchy-Schwarz and \(\mathrm{tr}(S)=1\). Testing \(u-U\) and using \(Lu=2u+b\) gives \(2\operatorname{Var}_\Sigma(u)\le U^2(1-Q_0+b/U)\le0\). Thus \(u=U>0\) everywhere, removing the origin. The flow of \(x^\top\) preserves \(\nu\), because \(A x^\top=\nabla u=0\), and is \(x(t)=U\nu+e^t(x-U\nu)\). It is complete by this formula, closedness of the nonsingular boundary, and the bounded displacement on any finite time interval. Its differential \(e^tI+U(1-e^t)A\) is nonsingular for all real \(t\), so all curvatures lie in \([0,1/U]\). The gauge argument in §2 makes the set convex; it is bounded because any lineality would contradict \(T>0\). At a maximal-radius point the tangential projection of the position is zero, hence the radius is \(U\). Since the radius is everywhere at least \(U\), the set is the ball. At half its radius exceeds \(\sqrt2\), so its pressure is negative, contrary to \(b\ge0\). This covers the zero case without appealing to a shrinker classification. All possibilities for the positive tilted deficit are excluded.

## 5. Equality, including unrestricted half-mass minimizers

On \(1/2<m<a_*\) the profile \(j_3\) itself is the smooth lower support at any minimizer, with \(a=1+2/r^2<2\) and \(b=b_3>0\). The equality argument in §3 forces the centered ball. At half the same coordinate argument in §4 shows that every **unconditional** minimizer is a ball or complement: mixed signs and split directions are strictly costlier, the nonnegative-pressure down-set is impossible, and on the convex orientation the one-sided bound \(b\le b_3\) together with \(P=j_3\) gives equality in §3.

For an arbitrary centrally symmetric half-mass minimizer, use the equipartitioning orthogonal planes from Milman's proof of Lemma 2.3. Reflect the restriction to each of the eight open octants individually into all octants. All eight competitors have mass \(1/2\), with perimeters \(8P(E;Q_i)\) by Lemma 2.1. Since each costs at least \(I_3(1/2)\) and their average is at most \(P(E)\), all attain equality and the original set's perimeter on the cutting planes is zero. Each reflected set is thus the same-radius centered ball or its complement. Adjacent restrictions cannot use opposite choices: their BV traces on the shared open face would differ a.e., producing positive seam perimeter. The octant adjacency graph is connected, so the choice is globally constant. This inference uses the already established unconditional classification, not a claim that unconditionalization by itself is rigid.
