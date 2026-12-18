# Cold audit of the outer-arc assembly in the manuscript

Scope: the actual `revision/supplement/outer.tex` and the interfaces it uses in `revision/symmetric-perimeter.tex`. I did not consult the other full-audit reports, rerun the arithmetic, inspect the primary coefficient arrays. This is an independent logical-interface audit, not verification of S051, S059 or all finite certificates from their originals. Only this report was written.

Reviewed snapshots:

- `outer.tex`, 490 lines, SHA-256 `8013fef715ba98bab42c4241056e1c9123c104170a4e1de70c0f63fd3d150b5a`.
- `symmetric-perimeter.tex`, 2973 lines, SHA-256 `11784b06cf658bbffee1876ca17bc47c3d4b3a6427ca63c42596d3841e32c77c`.

Line references below refer to these snapshots. Labels identify the passages if the files subsequently change.

## Verdict

The continuation architecture is sound **as a conditional assembly**. Finite attainment and a uniform bound on effective dimension prevent the growing-dimension escape that would otherwise defeat local cylinder isolation. A right-hand exact branch gives the correct one-sided pressure bound. Classification at a true lower knot, followed by local isolation of both adjacent cylinders, starts the next phase. This does not need the half-mass value, the sweep bound, or the one-contact proposition.

The actual manuscript still needs several explicit repairs before this can be treated as a closed proof of the outer interval. The most substantive are the moving-mass local-isolation statement and its strict-radius hypotheses, the missing contradiction assumption in the circumradius argument, and a moving-center formulation of the double-zero transfer at the true ninth-rank tie. The manuscript correctly leaves the analytic and certificate inputs as premises at `outer.tex:486–490`; finite-program success alone does not discharge them. I found no counterexample to the claimed outer value formula in this reading.

## 1. No circular use of the half-mass conclusion was found

The dependency direction in the supplied main manuscript is appropriate:

1. Local variations, curvature cutoffs, and the sign/convexity argument precede the half-mass sweep application. The finite-attainment proof explicitly uses these local results, not the sweep or one-contact conclusion (`symmetric-perimeter.tex:1757–1767`).
2. Strong concavity of the dimension-free profile follows from fixed-dimensional local upper supports and the limiting peak bound (`1838–1854`). This uses an upper bound from balls and the limiting peak, not an equality assertion at half mass.
3. The product test in the completion of finite attainment (`2092–2129`) gives positive mean support, a compact smooth convex factor, and the effective-dimension bound for **every actual dimension-free minimizer**. The main proposition expressly restricts its rank estimate to factor dimension at least two (`121–130`).
4. Terminal slab initialization uses an upper hazard bound for non-slab compact cores and the ordinary Gaussian lower bound as mass tends to one (`outer.tex:188–201`). It does not need a half-mass contact.
5. The outer result then supplies the hypothesis of the main manuscript's `Theorem main` (`2159–2183`). The proof of that theorem treats equality on `[tau_8,1)` as an assumption and does not feed its later rank-floor or pressure conclusions back into the outer construction.

Keep this direction explicit. In particular, the lower support, pressure and curvature inputs for an outer row must come from its listed outer sources and ordinary/product stability, not from `rankfloor` or the completed-graph comparison in the main section that already assumes `outer`.

## 2. Quantify local isolation at varying masses, and record its strict range

**Locations:** `outer.tex:30–53`, `136–177`, labels `out-local` and `out-continuation`.

The local estimate is stated for an even set of the **same mass** as a fixed cylinder. The two applications use minimizers whose masses tend to the contact mass. They must be compared with cylinders of their own masses, not the fixed limiting cylinder. The intended repair is short and does not need a uniform theorem over all ambient dimensions.

State the S051 input with both constants quantified. For fixed `N`, rank `r`, and a compact radius interval `Q` in the strict range, there must be `eta>0` and `c>0` such that the displayed inequality holds whenever `R in Q`, `gamma(E)=F_r(R)` and the distance to the rotation orbit of `K_R` is below `eta`. Do the same for a compact positive interval of slab radii. The current “constants can be chosen uniformly” should explicitly include the neighborhood radius, not just the quadratic coefficient.

Then write the application. If `m_i -> m_*` and the limiting minimizer is `O K_{R_r(m_*)}`, take `K_i=O K_{R_r(m_i)}`. Radius continuity gives `gamma(K_i triangle O K_{R_r(m_*)}) -> 0`; hence `E_i` is in the uniform neighborhood of `K_i`. The conclusion is `P(E_i)>=j_r(m_i)`, exactly the inequality needed at `161–162` and `173–175`.

The assertion at `170–171` that both knot radii lie in the strict range also needs an identified scalar premise or lemma. A convenient finite list is

`R_r(tau_{r-1})^2 < r+1`, for `2 <= r <= 9`.

Together with monotonicity of `R_r` and the main manuscript's median bound, this gives the required strict range throughout each relevant closed phase and for both ranks at each lower knot. Indeed `R_r(m)^2 > r-1` for `m>=1/2` follows from the median lower bound. The upper inequalities do **not** follow merely from ordered crossings, and the non-strict stability cap of a minimizing cylinder would not replace them. Cite their exact certificates. No arithmetic was rerun here. For proving only through `tau_8`, isolation of rank nine is needed only if one also claims an onset below that final knot.

The spectral sentence at `48–50` needs a minor qualification: `min{2r/R^2,2}` is the relevant lower spectral bound when both spherical and free-coordinate modes are available. For `N=r` there is no free-coordinate eigenvalue two. The sufficient strict range remains valid, but it should not be called the exact first eigenvalue in every ambient dimension. Slabs are already handled separately.

### Why growing dimension is not an additional obstruction

Choose a compact mass interval inside `(1/2,1)` around the contact. The main finite-attainment proposition bounds every effective dimension there. Rotate each minimizer's compact core into a fixed finite coordinate space, pad with Gaussian factors, and pass to a subsequence in that fixed space. One may enlarge the space to include all candidate ranks needed for the comparison. The rotation group is then compact. Gaussian BV compactness gives global convergence in Gaussian measure by local compactness and the Gaussian tail bound. Continuity of `I_infinity` and lower semicontinuity give a limit minimizer and convergence of the perimeters. Thus no dimension-independent local constant is required. This argument would fail at a sequence of masses tending to half; the outer proof never needs such a sequence.

## 3. Make the continuation contract and the terminal slab domain explicit

**Locations:** `outer.tex:55–94`, `136–177`, `188–224`.

The first-deficit argument has the right orientation. An existing exact left neighborhood of the upper endpoint makes the supremum of deficient masses lie below that endpoint. If the lower endpoint alone were deficient, continuity would also give deficient masses immediately to its right, so the supremum is above the lower endpoint. The limit is therefore an interior contact. A positive-mass variation gives `-b_k <= -b`, or `b<=b_k`, as written. No two-sided differentiability is required, including in the subsequent lower-knot classification.

For each phase, state the contact-exclusion input as a precise contract rather than only a source grouping:

> For every `m in [tau_k,tau_{k-1})`, every smooth compact convex core of an actual dimension-free minimizer satisfying `P=j_k(m)` and `0<b<=b_k(m)` is the rank-k ball, except that the rank-(k+1) ball is also permitted at `m=tau_k`.

The contract includes **all** effective dimensions, all pressure endpoints and the genuine endpoint equality case. The tail exclusions, finite rows and planar reduction must together prove it. For phase one replace the upper endpoint by the established terminal slab interval when running the first-deficit argument. A certificate only for an interior mass interval, only a strict pressure inequality, or only round contacts does not meet this contract.

After proving the value by contradiction, classify all minimizers at the lower knot using this same contract. To obtain a common onset of the next phase, argue by a sequence of masses tending to the knot at which a deficient or noncylindrical minimizer exists. The fixed-space compactness argument above puts its limit in one of the two classified rotation orbits. Uniform local comparison at its own mass then rules out the older rank and forces the newer one. This establishes an onset for **all** minimizers, not merely existence of a cylindrical minimizing sequence.

At `159–160`, insert monotonicity of `A_n(b)` in `b` alongside the stated monotonicity in rank. It follows directly from the decreasing `Lambda_b` representation, or from the increasing chi hazard and the increasing pressure radius. This supplies the missing intermediate inequality in

`P/(1-m) <= A_n(b) <= A_n(b_k(m)) <= A_k(b_k(m)) = j_k(m)/(1-m)`.

The rank-cap display `out-rank-cap` needs the explicit restriction `n>=2`. It is not a bound for slabs of arbitrary radius. For a slab, `b=U=R`, so both displayed caps fail for large `R`; the main manuscript correctly treats factor dimension one separately. With the restriction, the terminal argument is direct: non-slab minimizers have uniformly bounded hazard, whereas ordinary isoperimetry makes the actual profile hazard diverge near one. If the edge monotonicity is only supplied for `n>=3`, leave `n=2` to the planar classification. No last-deficit step can substitute for the full low-rank exclusions needed to extend this terminal interval to the exact slab–disk knot.

## 4. The circumradius derivation omits its contradiction assumption

**Location:** `outer.tex:245–266`, especially `255–257`, label `out-radius-quartic`.

Here `L_n` is an intended upper bound on the circumradius. As written, the text uses `u>=L_n |nu_e|` for a longest-pole direction. This does not follow from `r<L_n`. The support inequality supplied by a longest pole of actual length `R_max` is `u>=R_max |nu_e|`, which is weaker when `R_max<L_n`.

Fix the derivation by beginning:

> Suppose, for contradiction, that `R_max>=L_n`. For a longest-pole direction `e`, symmetry and convexity place both `+L_n e` and `-L_n e` in the core. Thus `u>=L_n |nu_e|`.

Then derive the necessary quartic and its admissible interval under that assumption. Certified strict positivity rules out `R_max>=L_n` and proves the advertised cap. Retain the cited pressure-monotonicity premise for replacing `b` by `b_0,n`. The proof must also identify why its pole parameter lies in the certified interval `b_0,n<z<=sqrt(n+1)`; an interval certificate cannot itself supply that geometric restriction.

This is an actual missing hypothesis in the displayed explanation, with a natural repair. It is not evidence that the underlying radius certificate is false.

## 5. Recenter the double-zero transfer at the true knot

**Location:** `outer.tex:456–473`, label `out-knot-reserve`.

The text correctly recognizes that an absolute error bound cannot preserve an allowed double zero. However, the stated reserve is centered at `R_0`, while the asserted only zero is at the different true radius `R`. The sentence saying that parameter variation has error proportional to “the same quantity” is insufficient unless it explicitly means a recentered comparison.

An unshifted estimate of the form

`|Q_R(r,u)-Q_R0(r,u)| <= eta ((r-R_0)^2+r-u)`

cannot generally move a unique double zero from `R_0` to `R`: at `(r,u)=(R_0,R_0)` its right side vanishes. Likewise, subtracting an error smaller than the displayed reserve in the original coordinates would leave a positive lower bound at the allowed true sphere. The statement `0<R-R_0<10^-60` does not fix this vanishing-order issue.

Give the precise normalized remainder used by the primary proof. One suitable form compares

`Q_R(R+s,R+s-t)` with `Q_R0(R_0+s,R_0+s-t)`

after removing the specified linear mass term, and bounds the error by `eta(s^2+t)` with `eta<10^-6`. The reserve in true physical coordinates is then proportional to `(r-R)^2+r-u`, which vanishes at the correct sphere. State the separate sign/slack in `omega`, the dependence on the true density and primitive, and the common domain on which the translated comparison holds. An equivalent invariant factorization is also sufficient.

I did not inspect the primary V077 transfer and do not assert that it lacks this repair. The manuscript's current summary does not expose it. Because this equality case starts the next phase at earlier knots and supplies the exact outer boundary at `tau_8`, a merely decimal-knot or uniformly approximate exclusion is inadequate. The analogous exact-knot obligation applies to every earlier row, not just V077.

## 6. Required gates before the finite results can be used

The tables are a useful index but do not by themselves constitute the following coverage proof. Keep these gates explicit in the assembled theorem or in a versioned lemma to which it refers.

| Stage | Necessary scope before proceeding |
|---|---|
| Global input | Off-half finite attainment for every mass, convex smooth reduction for every minimizer, uniform bound on effective dimension on compact mass intervals; finite-perimeter local isolation including cylindrical tails and uniform radius neighborhoods. |
| Terminal slab | Non-slab rank caps with `n>=2`, valid edge-hazard monotonicity in its full dimension range, and planar handling wherever that monotonicity starts above two. |
| Each phase 1–7 | The complete contact contract above, including the dimensions above the finite range, pressure/support subdivisions with no gaps, and the true lower-knot round exception. Then local isolation of both adjacent ranks to start the next phase. |
| Eighth aperture | Contact equality `P=j_8(m)`, `m in [tau_8,tau_7)`, one-sided pressure bound, exterior hazard, and rank cap before the `n>=48` exclusion. Hazard floors and a proved circumradius cap before short-support tests. |
| Eighth finite rows | Every actual `9<=n<=47` and every permitted pressure belongs to a row whose own support, curvature, spectral-price and field-bound hypotheses have already been obtained. The actual pressure is fixed over the whole core. No field may be selected pointwise merely because one of several candidate fields is favorable there. |
| Finite-to-analytic transfer | Positive cleared denominators, full continuous support coverage including `H=0` and `G=0` limits, mean-parameter endpoints, and both pressure/mass interpolation errors. The mass majorant `p_omega>=P=j_8(m)` must be part of the row contract: the displayed mass term has expectation `1-p_omega/P`, since `E[u/L]=1/P`. Its nonpositivity does not follow just from the zero-mean correction. |
| Equality at `tau_8` | The true-knot transfer with a vanishing-order bound centered at the true zero, plus the linear mass slack, must leave exactly the rank-nine sphere rather than strictly exclude it or leave an uncontrolled neighborhood. |

The main manuscript's free-coordinate tests are legitimate here because the objects are actual dimension-free minimizers. `outer.tex:179–184` correctly states this boundary. The same tests would not be justified for an arbitrary fixed-dimensional minimizer. Once the outer dimension-free value is established, the stated sandwich gives `I_N=J` for `N>=8`; at `tau_8` rank eight already fits, so rank nine need not fit for this value conclusion.

## Recommended disposition

Retain `Proposition out-assembly` as conditional until its named analytic inputs and exact contact contracts are discharged. Implement the local-isolation quantifiers, strict-radius references, `n>=2` restriction, circumradius contradiction assumption and moving-center knot transfer above. The main `Theorem main` currently has the correct boundary: it assumes the outer formula rather than claiming that the unvalidated finite package already proves it. This audit supplies no reason to assume the half-mass formula or to weaken the useful continuation mechanism, but it does not authorize removing those explicit premises.
