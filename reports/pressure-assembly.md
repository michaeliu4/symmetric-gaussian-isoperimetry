# Last analytic assembly check of the small-pressure exclusion

17 December 2026. Reviewed `revision/supplement/pressure.tex` against the primary notes in `src`, the recovered notes in `replays`, and the actual contact theorem in `revision/symmetric-perimeter.tex`. This is an assembly and hypothesis audit. I have not repeated the already executed scalar certificates, and this report does not independently re-prove the entire angular foundation or regularity theory. Only this report was edited.

## Verdict

The selected route covers **every positive pressure up to and including 1/4**, conditional on the explicitly retained contact, regularity, angular and spectral inputs. I found no use of the sharp half value, no necessary dependence on T129 §4, and no circular use of the low-pressure exclusion to initialize its own inverse. The normalized low-pressure argument is pointwise in each hypothetical contact with b>0, D>0. It does not require convergence of bodies as b tends to zero, an upper bound on dimension, or extension of a numerical check by continuity.

The present fragment should nevertheless receive the repairs below before it is called a fully explicit assembly. One displayed inequality has a genuinely missing hypothesis: the reciprocal dual bound requires the source function f-hat to be centered. Other issues concern the actual contact identity, precise imports and regularity wording. None of these requires altering a numerical constant or adding a half-value assumption.

## 1. Exact interface to the main manuscript

The main theorem labelled `main` assumes `outer`, namely I=J on [tau_8,1), and selects a **positive maximizing hazard displacement**, with masses 1/2<w<v<tau_8, w=tau_k, k>=9. Every actual minimizer at v has pressure -b, with

    b_(k+1)(w)<b<b_k(w),  k+1<=n,
    R_k(w)<R<R_(k+1)(w),  R<Eu,
    k<1+R(R-b)<k+1.

This is exactly the contact to which the pressure fragment may be applied. Neither an arbitrary stationary convex surface nor a prescribed-dimensional minimizer at mass w has these hypotheses. The current equality argument uses a strict tangent inequality even at v=w. See the article, Definition 7.3 and §§7.6–7.10, and the supplement, Lemma 5.4. The earlier derivation here concerns positive displacements only.

The opening claim that “the scalar part of S98s, with R139, gives” all of `pr-knot` overattributes the sources. S98s (s.1) and R139 supply the two pressure bounds only. The integer dimension conclusion and R<Eu come from `main`; a>=b/2 comes from ordinary stability (T250 §1 or the main `geom2`). It is important to cite these separately. S98s (s.2), which requires prescribed ambient dimension N=k+1 and an unrelated supporting-line maximum, is not imported.

**Recommended displayed interface.** Write the actual identity before any exterior estimate:

    D_b(x_*)=(1-v)/I(v)=(1-w)/J(w)
      = E integral_0^infty exp(-bz-z^2/2)
          product_i[(1+z kappa_i) exp(-z kappa_i)] dz,
    x_*=1/R,
    D_b(x)=integral_0^infty exp(-bz-z^2/2-(1-bx)R_x(z)) dz.

Here R_x(z)=integral_0^z r/(1+xr) dr, as later defined in the fragment. State explicitly that v is the actual body's mass and w the cylinder knot mass. The words “the exterior identity ... is retained” are not an adequate standalone definition of the indispensable hypothesis, although the main manuscript supplies it.

For x_*<b, an elementary derivation avoids any unstated radius estimate. R139 gives b>1/sqrt(k), hence 1/b^2<k. The function R↦1+R(R-b) is increasing for R>b and takes value 1/b^2 at R=1/b. The contact rank bracket therefore gives R>1/b. Also a<x_* follows from R<Eu. The defect D=E|nu-aY|^2 cannot vanish: if it did, Y=nu/a everywhere and the core would be the centered sphere; its exterior identity would give D_b(x_*)=D_b(a), contrary to x_*>a and strict monotonicity. All subsequent divisions by bD or b²D are thus legitimate for each actual contact.

The main file presently remains a separate paper with a conditional profile theorem and a contact reduction; it does not itself invoke `pr-exclusion` or input `pressure.tex`. That is an integration boundary, not a proof of the full value formula. A later global assembly must explicitly combine outer equality, this contact theorem, small-pressure exclusion and the separately justified large-pressure exclusions. It must not silently turn this conditional fragment into a claim about all minimizers.

## 2. Half mass and initialization of inverses

The selected entry chain is S12 for b<=.15, S15 for b<=.18, S22 for the next bands, and S28 for b<=.25. Their common inputs are those of **T250 §1**, not the narrower exclusion theorem of T250 §2. This distinction should be stated in the fragment.

T134's opening setting assumes M-bZ>0 (Z=EA²), but its exterior identity, its scalar moment comparison, and its **lower** Schur bound do not. Those parts only involve positive M+tZ. The permissible order is:

1. Ordinary stability gives the mean matrix floor and Lambda>=0.
2. The exterior loss gives a shared bound on Lambda plus the damped curvature deviation.
3. Its lower Schur bound traps the largest generalized eigenvalue of (Z,M).
4. Only then invert M-bZ and use the upper inverse-normal inequality.

S12 obtains Z<2.5M before inversion, so b<=.15 gives M-bZ>0. S28 obtains Z<3.2M before inversion, so b<=.25 again gives a strict positive inverse. The corresponding intermediate entries follow the same order. T250 §1 directly derives the needed inverse trace from ordinary odd positivity and M-bZ>0. Its proof does not import the half-winner assumptions in the introduction of T124–125.

Thus even T129 §§1–3 are optional for this selected entry route. If retained as a separate off-half inverse gate, their correct replacement for the older B048 rank-floor input is the main `rankfloor` lemma: extend the monotone completed real-rank graph to the known rank-eight ball at M=tau_7, infer n>=8, and then obtain the curvature-3 bound. This uses no equality I(1/2)=1/sqrt(pi).

**Do not import T129 §4's displacement-dependent improvement.** Its term proportional to the actual delta=v-1/2 uses P>=c-b delta from the sharp half value. The main contact theorem only provides I(1/2)<=c. At a selected positive contact, one can instead use equal hazards and h>2c to get

    ((1-2delta)c)/I(v)=2c/h<1.

This yields the coarse 3b logarithmic exterior budget, but not the stated negative delta term. Nothing in the selected S12→G303, medium, or quarter chain inspected here needs that stronger term. T132's optional half-based b_min formula is likewise unnecessary.

## 3. Ordinary odd positivity and spectral gaps

T244 §1 proves the unshifted odd drift form in every dimension from ordinary even stability. For odd h with E(h nu)=0, the n components h nu_i are admissible and their summed form is E|grad h|²-Eh². For a general odd h, subtract its position correction first. This suffices for T223 and T246. **Correction following a second reading.** It does not give the unshifted Jacobi inequality for T258, G312 or G314. For those applications the actual dimension-free minimizer remains minimizing after adjoining a free Gaussian coordinate t. For every odd scalar h the centered even speed ht, first with odd cutoffs in t, gives by stability E|grad h|² ≥ E(qh²) since Et²=1. Sum over components. This suffices without R359's stronger ordinary-stability argument. No positive gap above position modes follows from this argument.

The quantitative gaps are distinct imports. With n=d+1, their index d+2 is exactly n+1 in T213. T213's shifted Schur complement then yields Rcal>=sigma C0. Neither a lower bound for the first odd eigenfunction nor a gap for an unrelated frame is substituted.

The quarter ordering is sound and should remain explicit:

* S28 gives d<=83 before any quantitative spectral lift; T268's d<=87 row applies.
* S29 gives the broad tuple. T270a, rather than T270 row 1, supplies y>.67; the dimension identity gives d<65, permitting the d<=68 row.
* R271 and T270 row 2 give y>.76 and d<=46.
* The .49 row is now available for S30. The special T270 comparison excludes the exceptional d>=34, D<=.11 use before the stronger row is applied.
* R272, the repaired t<.63 step and T270's final row provide the final quarter aperture.

These facts agree with the dimension identity in `pr-dimension`. The b<=.15 route has no numerical odd-gap or dimension cap, which is essential for pressures approaching zero.

## 4. Missing centering in the reciprocal dual display

As written, `pr-dual` defines a functional on centered even h but does not define f-hat or assume E f-hat=0. The asserted bound is not valid for arbitrary uncentered f-hat. For example, constant f and constant nonzero f-hat make the functional zero, whereas its claimed right side can be negative by choosing q_0 f large with the same sign. Centering is therefore a mathematical hypothesis, not merely notation.

**Complete remedy.** Define f=nu^T G nu, let f°=f-Ef, require f-hat to be even and centered as in G305 §3, and define

    ||ell||_{-1}² = sup_{h even, Eh=0}
       [2 E(f-hat h)-2q_0 E grad f·grad h-E|grad h|²].

Set k=h+q_0 f°. This supremum equals

    q_0² E|grad f|²-2q_0 E(f f-hat)
       +sup_{k even, Ek=0}[2 E(f-hat k)-E|grad k|²].

Ordinary stability bounds the remaining supremum by
E[f-hat²/(1+q)], after enlarging from centered even k to all scalar k. This proves precisely `pr-dual`, including its negative cross term. The original terminal notes already use the centered f-hat, so the repair changes no terminal calculation.

## 5. Regularity and matrix identities

The main contact theorem explicitly supplies a smooth compact convex factor, whereas the pressure fragment opens with “strictly convex.” That stronger wording is not explicitly proved by the cited theorem statement. The local matrix identities require A>=0, compactness and a positive support; F,N and Sigma are positive definite in a full-dimensional compact core. The angular quotient theta=tr A³/q additionally requires q>0 or a justified extension at q=0.

A direct repair sufficient for the angular denominator is already available in T245 §2. For the mean curvature H>=0, the stationary Simons trace equation is

    Delta_gamma H=(1-q)H-bq.

At a zero of H, positive semidefiniteness implies A=0. The strong minimum principle for this linear equation with locally bounded coefficients, using Delta_gamma H<=H, makes H identically zero if it vanishes anywhere. A compact boundary cannot be flat. Thus H>0 and q>0 everywhere. This removes all angular denominator problems without assuming each principal curvature is positive.

For any step that really needs A>0, supply the tensor strong maximum argument rather than silently strengthening the main theorem. The same stationary tensor equation is Delta_gamma A=(1-q)A-bA² in intrinsic covariant notation. Its null-eigenvector reaction vanishes, and the constant-rank/parallel-kernel conclusion for a nonnegative tensor gives a flat factor; compactness excludes it. That argument must be supplied with its precise tensor maximum principle if retained. Alternatively weaken the fragment's opening to smooth compact convex and note that its audited estimates only require nonnegative principal curvatures and q>0. I have not independently re-proved the entire tensor maximum principle in this check.

I independently checked the algebraic interfaces `pr-inverse`, `pr-excess`, `pr-fit`, `pr-normal-fit` and `pr-polar`. Their noncommutative ordering and signs are consistent. In `pr-inverse`, positivity is of the diagonal weights (Sigma J0)_ii in a U eigenbasis, not Loewner positivity of the product Sigma J0. In `pr-excess`, spectral Cauchy forces a strictly positive denominator when g>y c/D. The fitted normal identity uses tangent/normal orthogonality and the zero mean of A-L0 Pi. The polar identity keeps the signed -v H:L0 term. There is no additional independent variance gain to add.

## 6. Imports needed for the quarter terminals

The aperture table is not by itself the hypothesis list for the terminal notes. In particular the G303 input also includes R253's angular moments at its final z=0 row. G305 uses the upper support bound y<=1-.575 gamma D, not only the lower envelope displayed in the table. The quarter terminal requires intermediate estimates not explicitly named in the current path table.

The remedy is to append explicit arrows, with their hypotheses checked before each use:

    quarter final aperture
      -> G311, G312 and the appropriate T271b/T271c/T272 reciprocal prices
      -> S-OPTION-32 and R274a
      -> G313 with the complete amendments G313b
      -> S-OPTION-33, R273, R275 and R275a-below -> G314.

For the small corner D<=.0676 and R_e<=.072, G313b imports G313's definitions and proof, the R274a bound kappa<.312 and S32's affine normal-price bound. It then activates T271c only after its refined rho,K,gamma bounds. These are not consequences of the five-coordinate table alone. For the complement G314 imports S32, and its narrower row needs R275a-below when R_e<.05. The present prose correctly identifies that last gap repair, but should identify the other imports with equal specificity.

The G313b treatment of lambda<.16 is legitimate: freeze the enlarged kappa ceiling at its .16 value, make the allowed pressure substitution and then increase lambda to .16 using the proved favorable derivative. No physical point is discarded. The complement tests overlap at D=.0676 or R_e=.072; their inner subdivision likewise overlaps at D=.12 or R_e=.10.

## 7. Repairs already correctly preserved and endpoint coverage

The fragment preserves the three important quarter repairs:

* derivative bounds are re-established through b=.25, rather than extending T260b's original b<=.18 statement by assertion;
* the first T270 segment separates theta<a from theta>=a, paying the two alternative sign cases rather than pretending K_s<.08;
* the unavailable T269a reference is replaced by a new T269 parameter choice. Under a hypothetical t>=.63, lambda/t<.5 follows from lambda<.31. The angular maximum is bounded by .175; sqrt(2lambda(1-lambda/gamma))<=sqrt(.305) follows from gamma<.61. The displayed one-variable contradiction then establishes t<.63 before T270's last row.

The explicit intervals cover (0,.15], (.15,.18], [.18,.20], [.20,.22] and [.22,.25]. Every join and .25 are covered by closed inequalities within one of the applicable proofs. No b=0 case is claimed. Normalization by epsilon=b²D is permitted separately at each contact, so an unbounded sequence of dimensions or vanishing positive defects cannot evade these pointwise exclusions. The reference to all k>=45 in the lowest band is appropriate, not a finite-rank reduction.

## 8. Preservation and reproducibility scope

The named primary notes are integral mathematical inputs, not optional supporting documentation. The final package must carry both the pinned primary tree and the repaired audit text. In particular T256a and T266a are recovered under `replays`, not the root `src` directory. T260b is present under `replays/medium`; its original scope remains .18. Preserve these locations in a source map or use exact local paths in the supplement.

I did not rerun scalar certificates. Their claimed margins and exhaustive reductions remain those of the existing independent low, medium, quarter and angular reports. This last check verifies their logical placement and supplies the missing centering and contact-interface statements. It does not promote the full profile theorem or discharge the separate outer, cap, large-pressure and regularity foundations.
