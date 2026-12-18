# Positive curvature, compact factors and product stability

Read-only mathematical check, 17 December 2026. I examined the current manuscript and the relevant supplement fragments directly, before consulting the source notes mentioned below. Only this report was written.

Reviewed source hashes (SHA-256):

- `revision/symmetric-perimeter.tex`: `11784b06cf658bbffee1876ca17bc47c3d4b3a6427ca63c42596d3841e32c77c`.
- `revision/supplement/front.tex`: `1d27574ce31c708eb8060ecebf720aa17c08c98ceb0dc5f970dfe28a1c31cf49`.
- `revision/supplement/pressure.tex`: `35781d4d2a682bdea4f0c063f9cbf17c060d0d21bd477b1c0245131ac4694f51`.
- `revision/supplement/outer.tex`: `8013fef715ba98bab42c4241056e1c9123c104170a4e1de70c0f63fd3d150b5a`.

Line numbers below refer to these versions. Section names and labels are the more durable locators.

## Verdict and required insertion

The stated local-variation framework gives the regularity, orientation, compact essential factor and spare-line stability needed at a positive Section 7 contact. I found no circular use of the dimension-free value formula in that geometric reduction. The quasiminimizer regularity theorems already cited in the manuscript are the standard external inputs; this report checks their applicability and the subsequent deductions, rather than re-proving those general theorems or certifying the other parts of the manuscript.

**One proof insertion is needed.** The current manuscript proves `A >= 0` and a smooth compact convex essential factor, but it does not prove `A > 0` on that factor. Smooth convexity alone does not supply positive principal curvatures. The supplement's `pressure.tex`, lines 15–18, already assumes a strictly convex core, and some underlying inverse-curvature and log-determinant calculations need the stronger, explicit conclusion that every principal curvature is positive. The lemma below establishes exactly that conclusion from the manuscript's own tensor equation. It applies to every such factor, not merely a selected minimizer or a generic point.

Put the lemma just after the compact factor is obtained in Section 6.1, around lines 1783–1793, or immediately before Section 7's first use. Cite it in the supplement's geometric setup and say **positive principal curvatures**, since “strictly convex” can also mean absence of boundary segments without positive curvature everywhere. The main theorem's original smooth-convex assertion needs no weakening.

## 1. Proposed positive-curvature lemma and proof

**Lemma.** Let `K` be a compact convex body with nonempty interior in `R^n`, `n >= 2`, containing the origin in its interior. Suppose its boundary is smooth and, with outward normal and `A = d nu`, satisfies `H = u - b`, `u = Y dot nu`, for a constant `b >= 0`. Then `A` is positive definite on every tangent space. For this fixed body there is a number `c_K > 0` with `A >= c_K Id` everywhere.

**Proof.** The boundary is connected. For example, radial projection from the interior origin identifies it with the sphere. Convexity gives `A >= 0`. Write `D = Delta_Sigma - nabla_(Y^T)` for the scalar drift Laplacian and its induced rough tensor operator. The identity already established in Section 4.2 is

`D A = (1 - q) A - b A^2`, where `q = |A|^2`.

Let `rho` be the least principal curvature. It is continuous and nonnegative. I check the nonsmooth minimum-principle step explicitly. Suppose a smooth scalar function `phi` touches `rho` from below at a point `p`. Choose a unit eigenvector `v` of `A(p)` for `rho(p)`, and extend it locally as a smooth unit tangent field `V` with `nabla V(p) = 0`. Then

`a = <A V,V> >= rho >= phi`, with equality at `p`.

Consequently `D phi(p) <= D a(p)`. In calculating the latter, the first-derivative terms involving `V` vanish at `p`. The remaining second-derivative term is `2 rho(p) <D V,V>(p) = 0`, because `|V| = 1` and `nabla V(p) = 0`. Therefore

`D phi(p) <= (1-q(p)) rho(p) - b rho(p)^2 <= rho(p) = phi(p)`.

Thus `rho` is a viscosity supersolution of `-D rho + rho >= 0`. The scalar strong minimum principle says that a nonnegative such function on a connected manifold is either everywhere positive or identically zero.

At a point maximizing `|Y|^2/2`, one has `Y^T = 0` and

`0 >= Hess_Sigma(|Y|^2/2) = Id - u A`.

Here `u > 0` because the origin lies strictly inside the convex body. Hence `A >= Id/u` at this point and `rho > 0` there. The identically-zero alternative is impossible. Positivity everywhere and compactness give `min rho = c_K > 0`. This proves the lemma.

For completeness, the scalar strong minimum principle used here can be seen directly from the lower-test inequality. If the positive set had a boundary point in a coordinate chart, take a small coordinate ball contained in the positive set and tangent to its zero set. On its outer annulus use `w = exp(-alpha |x-y|^2) - exp(-alpha r^2)`. For sufficiently large `alpha`, uniform ellipticity gives `(D-1)w > 0` throughout that annulus. A small positive multiple of `w` lies below `rho` on both boundary spheres, and the lower-test inequality prevents an interior negative minimum of their difference. At the tangent zero, extend `w` across the outer sphere, where it is negative. It is now a smooth lower test for `rho` with `(D-1)w > 0`, a contradiction. This supplies the required minimum principle without assuming the least eigenvalue is smooth.

This proof was reconstructed from the tensor identity and the farthest-point Hessian. The archive also contains the same route in `src/S98zg-CAYLEY-AND-TWO-SIDED-BOTTOM-RANK-APERTURE.md`, Section 1, and `src/R170-R175-ENDPOINT-OBSTRUCTIONS-AND-CANDIDATE-BYPASSES.md`, the R173 portion. Those source notes support provenance; their “checked” descriptions were not used as the proof.

### Exact scope of the conclusion

Apply the lemma **after removing the free factor**. The original cylindrical hypersurface has zero principal curvatures in its free directions. The ambient matrix extension of `A` also has its normal vector in the kernel. Only the intrinsic tangent operator of the compact essential factor is positive definite. This distinction matters for an inverse or determinant of `A`.

For a fixed factor, all derivatives, intrinsic `A^{-1}`, and `log det A` are smooth and bounded on its compact boundary. Thus their Gaussian integration by parts has no singular or infinite-end boundary term. In particular, the intrinsic identity used in S98zg is legitimate:

`E sum_(i,j,k) (nabla_k A_ij)^2/(kappa_i kappa_j) = d(1-Eq) - b EH`.

This follows by applying `D` to `log det A` and integrating. It uses the tangent determinant, not the determinant of the zero-normal extension. There is **no uniform lower curvature constant over all minimizers or a varying mass sequence** in the proof above. Any later passage to such a limit must use estimates independent of `c_K`, or avoid that limit. The comparisons that fix one actual minimizer may use its positive constant to justify the identities before deriving uniform estimates.

## 2. Local regularity and cutoff chain

The needed facts come from Section 4.1, lines 950–1140, and Section 4.2, lines 1172–1262. The finite-attainment reduction does not need the phase-field sweep construction or its singular-varifold classification.

**Existence in fixed dimension.** Bounded Gaussian perimeter gives ordinary BV bounds on every fixed Euclidean ball because the Gaussian density is bounded below there. A diagonal subsequence converges locally in measure. The Gaussian mass outside a large ball is bounded independently of the sets, so convergence is global in `L^1(gamma)` and preserves the prescribed mass. Evenness passes to the limit, and weighted lower semicontinuity gives a minimizer. For the restricted profile, the local-path lemma supplies the extra closure property below `C`. Section 7 uses the full profile, so this restricted-path closure is not an extra prerequisite for its minimizers.

**Ordinary local quasiminimality despite the even constraint.** Two disjoint pairs of reduced-boundary neighborhoods provide odd smooth volume-repair fields. Such fields can be chosen before smoothness, using the reduced-boundary blow-up and divergence formula. Their volume derivative is nonzero and their perimeter cost is linear in the small flow parameter. One fixed pair avoids any sufficiently small modification ball and its reflection. Given an unrestricted local competitor `F`, both `F union (-F)` and `F intersection (-F)` are even. Repairing their volumes and adding the two minimality inequalities, then using perimeter submodularity, gives

`P_gamma(E) <= P_gamma(F) + K gamma(E triangle F)`.

This argument includes a ball centered at the origin; it does not require separate disjoint copies of that ball. The density-weight substitution in lines 1016–1036 is valid: for `a = epsilon/w` between zero and one, the BV product rule applied to `(1-a)1_E+a1_F` bounds the weighted variation by the convex combination of the two variation measures plus the derivative of `a`. Coarea supplies the corresponding comparison for that function. Cancellation gives the Euclidean volume-error quasiminimizer inequality.

This is the ordinary codimension-one perimeter quasiminimizer hypothesis for the regularity, density, and blow-up theorems cited there. It gives smoothness away from a closed set of dimension at most `d-7`, local area growth `O(r^d)`, and perimeter-minimizing tangent cones. Local volume-preserving comparisons between two regular patch pairs give one pressure constant, including across different components. Bootstrapping the prescribed smooth mean-curvature equation gives smooth regular charts.

**Tail and curvature control.** Truncation outside a large centered ball, with volume repair in a fixed inner region, yields the displayed Gaussian perimeter-tail estimate. It supplies all polynomial position moments. The centered-bump stability calculation gives

`E(q f^2) <= E|nabla f|^2 + K(E|f|)^2`.

At a fixed outer radius, ordinary singular cutoffs have energy cost of order `sum r_i^(d-2)`. Removing them first proves polynomial `q` moments by Fatou. Applying the same estimate to paired ambient ball cutoffs gives `integral_(B_r) q <= K r^(d-2)`. Curvature-weighted cutoff energy therefore costs `sum r_i^(d-4)`, still removable because the singular dimension is at most `d-7`. Outer cutoffs are then controlled by the already proved moments. This order does not presuppose a global bound on curvature.

In particular `u`, with `|u| <= |Y|` and `nabla u = A Y^T`, lies in the weighted form domain. The negative-curvature tensor argument is also legitimate before global smoothness. It combines the compactly supported tensor test with stability before passing to the cutoff limit, giving

`(b/U)(E(eta |A_-|))^2 <= E(|A_-|^2 |nabla eta|^2) -> 0`.

It does not require an unproved global integral of `q^2` or `|nabla A|^2` merely to conclude `A_- = 0`.

## 3. Orientation, convexity, smoothness everywhere and splitting

For a dimension-free attaining minimizer at `m > 1/2`, a smooth upper support of `I_infinity` has slope equal to its outward pressure. The manuscript now proves concavity of

`I_infinity(m) + sqrt(pi)(m-1/2)^2/2`

by the bounds `I_n <= C_n`, `C_n -> 1/sqrt(pi)`. Symmetry therefore implies, for **every** supporting pressure at this mass, including a corner,

`lambda = -b`, with `b >= sqrt(pi)(m-1/2) > 0`.

The product test detailed below forces `U > 0`. Section 4.2 then yields `A >= 0` on the regular boundary and `u = H+b >= b`. No complementation is being silently made at the mass of the actual Section 7 minimizer.

The subsequent passage from local nonnegative curvature to a convex body is adequate. The measure inequality `(Y-z) dot D1_E <= 0` for `|z| < b` makes the density-one representative star-shaped about every such `z`. It contains `B_b`, and its homogeneous gauge is `1/b`-Lipschitz. One way to check the latter is to use the inclusion `t x+(1-t)B_b subset E` to infer `g(y) <= g(x)+|y-x|/b`, and then reverse `x,y`. Where the gauge is positive, rays meet the regular boundary transversely because `u >= b`. Its Hessian there is nonnegative. Almost every line in any fixed direction avoids the rays through the singular set; the projection of that ray set has zero `d`-dimensional measure. Along those lines the nonnegative gauge is convex on its positive intervals and glues convexly across its zero set. Continuity gives convexity on the remaining lines.

After convexity is known, every tangent minimizing cone lies on one side of a supporting hyperplane. Testing its stationarity with a radially decreasing cutoff times the normal to this plane forces the boundary cone into the plane, since the radial vector is tangent to a cone almost everywhere. The two-sided density bounds exclude the trivial cone. The remaining set blow-up is a half-space, with multiplicity-one boundary. Small-excess quasiminimizer regularity removes the putative singular point. This is why the later compact factor has smooth boundary everywhere, rather than merely almost everywhere.

Lemma `lem:split` applies to the closed centrally symmetric convex representative. Every unbounded sequence yields a line through zero by normalization, symmetry and closure. A line contained in a closed convex set is a translation direction of that set, as the lemma's convex-combination limit shows. Splitting these lines in finitely many dimensions leaves a bounded closed factor. It is compact and full dimensional in its remaining space because the original set contains `B_b`. The product boundary is smooth, so the boundary of this factor is smooth. Mass and Gaussian perimeter agree with those of the original cylinder. Any better competitor for the factor would give a better cylinder, hence the factor itself attains the same dimension-free infimum.

Its boundary is connected for essential dimension at least two. Essential dimension one is the centered interval, whose cylinder is a slab. It must be handled separately from formulas dividing by tangent dimension, `H`, `q`, or curvature. Section 7 correctly excludes it: an interval of mass above one half has radius greater than the half-normal median, whereas its pressure magnitude equals that radius and Section 7 has `b < .38`. Even the crude bound `Phi(.38) <= 1/2 + .38/sqrt(2 pi) < 3/4` suffices for this exclusion.

## 4. Spare-line tests, with exact centering

If `K` attains `I_infinity(m)` and `r >= 1`, then

`gamma(K x R^r) = gamma(K)` and `P_gamma(K x R^r) = P_gamma(K)`.

Since `I_(n+r)(m) >= I_infinity(m)`, this product is a genuine global minimizer in its new ambient dimension. Ordinary even constrained stability therefore applies there. This permission is specific to dimension-free attainment; it is unavailable for an arbitrary fixed-dimensional minimizer.

The boundary probability measure is a product, the squared curvature remains `q` from the original factor, and for `F(y,z)=f(y)g(z)` the index form factors exactly as

`Q_product(F) = E_z(g^2) Q_K(f) + E_z(|g'|^2) E_K(f^2)`.

**Test forcing convex orientation before compactness.** Take `f=u` and `g=z^2-1`. Both are even, `E_z g=0`, `E_z g^2=2` and `E_z |g'|^2=4`. Use even base cutoffs `eta_j` from the curvature-weighted lemma. Replace `g` by an even compact cutoff approximation and subtract its mean times a fixed even compact unit-mean bump. The product `(eta_j u)g_R` is exactly centered for each `j,R`, even though `eta_j u` need not be centered. Its form converges by the polynomial moments and the form norm of `u`. Stability then gives

`0 <= Q(u)+2 E u^2 = bU`.

If `U=0`, the ordinary centered-dilation stability identity (4.1) gives `u=0` in the boundary measure, hence on its smooth regular part. This contradicts `Lu=2u-b` with `b>0`. Thus `U>0`. This is valid for every finite-dimensional attaining minimizer, not merely the one chosen in the moving-contact construction.

**Odd tests on the final compact factor.** If `f(-y)=-f(y)`, choose `g_R(z)=z chi_R(z)` with an even cutoff `chi_R`. Then `g_R` is odd and exactly centered. The product is even under `(y,z)->(-y,-z)` and centered. Since `g_R -> z` in Gaussian `H^1`, the same formula gives

`0 <= Q_K(f)+E_K f^2 = E_K|nabla f|^2-E_K(q f^2)`.

This proves the supplement's spare-line inequality in `front.tex`, lines 80–94. Compactness makes passage to the limit immediate for smooth `f`; Sobolev and Lipschitz tests follow by approximation. The same argument applies componentwise to vector or matrix fields. It does not produce an additional positive spectral gap. Any claimed gap stronger than this remains a separate argument.

## 5. What compactness does and does not supply in the supplement

The moving-contact proof supplies attainment on a dense set. The negative-pressure rank bound and the positive lower pressure on a compact mass interval put the corresponding factors into a single fixed finite ambient dimension. Profile continuity then proves attainment at every mass. The product argument above applies to every attaining set and gives the uniform rank bound for all of them. This reasoning does not require convergence of hypersurfaces as their dimensions vary.

For `outer.tex`, lines 138–175, pad a sequence into that fixed dimension. Local BV compactness plus Gaussian tightness gives a subsequential Gaussian-measure limit. Because the masses and the profile are continuous, lower semicontinuity and the definition of `I_infinity` show that the limit is minimizing and that the perimeters converge. The limit can acquire additional free directions. Apply the geometric reduction afresh to the limit; do not infer a uniform circumradius, a common essential rank, or uniform positive curvature for the sequence.

The continuation argument then invokes `out-local`, a local inequality for **arbitrary finite-perimeter competitors close in Gaussian measure**, with constants uniform in a compact radius interval. BV compactness is sufficient for that input. Coercivity for smooth normal graphs alone would not suffice. The supplement explicitly retains the stronger local inequality as an input, with its source `S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md`. Its full proof and the outer contact exclusions are separate from the present geometric-core check. No `C^2` compactness or uniform curvature lower bound should be substituted for that input.

## Recommended minimal changes

1. Insert the positive-principal-curvature lemma and proof after the compact core is obtained, and cite it in the supplement. State explicitly that positivity is on the tangent bundle of the essential factor.
2. At the supplement's first product-stability use, optionally display the factored product index form above. This makes both parity and the cancelled unit term immediately checkable; the present conclusion is already correct.
3. Preserve the finite-perimeter scope of `out-local` and the separation between Gaussian BV compactness and smooth local stability. Do not add a uniform-curvature assertion for families.

With item 1 inserted, the geometric hypotheses concerning each Section 7 factor and the spare-line tests are justified by the manuscript's variational framework. This verdict does not verify the scalar certificate families, spectral-gap improvements, or all other supplement inequalities.
