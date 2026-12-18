# Final independent interface review

17 December 2026. Scope: the logical interfaces needed to remove the dimension-free hypothesis in `revision/symmetric-perimeter.tex`, with the assembled supplement and its current component files. This is a proof-interface review, not another replay of the finite programs, an independent reconstruction of every local comparison, formal verification, or acceptance of the complete theorem. Only this report was written.

## Verdict

**The reviewed interfaces pass, subject to the specifically imported geometric and finite comparison results. I found no concrete false implication or remaining circularity in these interfaces.** In particular, the actual-contact theorem does not need the dimension-free half-mass value; its strict pressure bracket applies to every minimizing core at the selected mass, including a corner. The positive tube comparison is at that core's own mass. The outer continuation uses a local comparison strong enough for its BV limit. The pressure and dimension reductions retain the same core throughout.

This is not, by itself, an unconditional verification of the claimed dimension-free formula. The presently read main theorem and several supplement propositions expressly retain premises. Removing that condition is justified only by an explicit closing argument invoking the included proofs of those premises, with the accepted corrections and exact certificate versions. A collection of conditional passes can close a proof when the dependency graph is complete; the word “conditional” in a scoped audit is not evidence of a mathematical defect. Conversely, a completed replay alone does not discharge its analytic transfer.

The remaining delivery obligation is concrete: state that the outer contact contracts, the small-pressure exclusion, the cap on the **actual** core, and every pair in the finite table have been established by specified included proof modules, then invoke the assembly proposition. Do not simply delete “Assume” from the main theorem while leaving these as unconnected assumptions. I have not inspected every leaf of those modules and therefore do not certify that the entire source-and-replay graph is closed.

## Material checked directly

I read the main finite-attainment/compact-factor statements, the compact-factor positivity lemma, Section 7's contact and tube arguments, the supplement's front, outer, pressure, cap, trace, low-rank, high-rank and large-rank interfaces, and the original `S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md`. I then used the corresponding reports to distinguish completed repairs from earlier audit limits and to track source versions. I did not rerun the expensive computations.

The main-source hash at this checkpoint is `e149d06aafe4b5639a195bf8d1d29d2632caacb00766efd98785b2828a78c8a1`; assembled `comparisons.tex` is `38e3f64a45e3610171711cebc906bca1cf151bd2a04f457f6644b4cce7016fe6`. Because drafting is ongoing, labels and component filenames below identify the reviewed arguments more reliably than final page numbers.

## 1. Global reduction and noncircular use of positivity

The dependency direction is sound:

1. Ordinary local variation, regularity, cutoffs and the sign/convexity argument precede the finite-attainment construction.
2. Concavity of the fixed-dimensional profiles and the limiting **upper** ball-peak bound give strong concavity of the limiting profile. No sharp half-value equality is used.
3. Moving the mass to a smooth lower contact supplies finite attainment densely. The product test then gives negative pressure and positive mean support for every actual dimension-free minimizer. Its dimension bound extends attainment to all off-half masses in a fixed padded dimension on each compact mass interval.
4. Outer continuation starts from the terminal slab regime and reaches `tau_8` without using Section 7's deficit exclusion.
5. Section 7 uses that outer result to select the strict contact. Its later rank-eight floor and curvature-three inequality do not feed back into the outer proof.

The pressure sign in the product test is correct: for the even, centered speed `u(z^2-1)`, stability gives `0 <= Q(u)+2 E u^2 = b E u`. Centered dilation and `Lu=2u-b` exclude `E u=0`. Adding a Gaussian line is legitimate here precisely because the set already attains the dimension-free infimum. The extra line changes neither the essential dimension `n` nor tangent dimension `d=n-1` in a certificate.

The inserted lemma `lem:positive` supplies positivity of the principal curvatures on the essential factor, not on its free Gaussian directions. Its lower-test inequality `(D-1)rho<=0` has the right sign for the strong minimum argument. At a farthest radial point `I-uA<=0` gives a positive least principal curvature. The annular barrier then excludes an interior zero. Thus, for each individual compact factor, `u>b`, `q>0`, and the normalized curvature variables used downstream are defined. No uniform lower principal-curvature bound for a sequence of factors follows or is needed. Slabs are separately excluded from the low-pressure contact by their radius/pressure; the rank cap is never applied to arbitrary slabs.

I did not re-prove the long moving-contact decrement, general regularity theory, or width theorem in this read. They remain upstream proof obligations, not conclusions of the interface argument.

## 2. S051 has the finite-perimeter scope required by outer continuation

I checked the supplied S051 proof directly rather than accepting its footer. Its architecture is adequate for arbitrary BV competitors near the cylinder, including defects in the Gaussian tails:

- The calibration defect controls the perimeter weighted by `Phi=min(|r-rho|,1)^2`. BV product/coarea and ordinary Gaussian isoperimetry give `integral Phi 1_(E triangle K)=o(D+G)` as the measure difference tends to zero. This is the needed tail estimate, not an assumption that the competitors are graphs.
- Aligning the lower eigenspace of the Gaussian second-moment matrix kills the mixed rotation moments exactly. Its spectral gap at the cylinder is positive and persists locally. The remaining mixed coefficients of the truncated radial displacement are `o(sqrt(D+G))`.
- Radial slicing separates rays with an upward jump; their cost is paid by the calibration defect. This gives the stated comparison between radial transport and the squared signed displacement.
- The product Poisson estimate has the correct even spectrum after removal of the mixed modes. The sphere/free-coordinate heat estimates provide a uniformly bounded gradient without subtracting an unbounded mixed polynomial from the bounded source.
- The signed radial flux estimate and Cauchy yield the necessary tangential cost. Choosing the shell width after the strict spectral margin closes the comparison. The final layer estimate gives `G >= c distance^2`.

These estimates are uniform on compact radius intervals in the strict range. They need not be uniform in dimension. For a full-dimensional ball the stated minimum of the sphere and free-coordinate eigenvalues is a sufficient lower bound even when the free mode is absent. For a slab, the two `S^0` component means agree by central symmetry after integration in the free coordinates.

The current `out-local` correctly quantifies both the quadratic coefficient and the neighborhood size. Its use compares an approaching minimizer with a cylinder of **its own mass**, in one fixed padded dimension. The strict-radius lemma supplies the finite list through rank nine. Gaussian BV compactness therefore suffices; no unproved smooth convergence of minimizers is substituted.

## 3. Outer endpoints and contact pressures

The last-deficit construction in `out-continuation` produces an interior contact because an exact onset already exists near the upper endpoint. A defect only at the lower endpoint is impossible by continuity. A rightward variation then gives `0<b<=b_k(m_*)`, in the written direction. It does not require differentiability of the profile.

For each phase the finite comparison must prove exactly `out-contact-contract`: all effective dimensions, every mass in the half-closed phase, every permitted pressure, and only the next round rank allowed at the genuine lower knot. Classification at that knot is needed to start the next phase, even if the eventual theorem only claims values. The current outer text retains this requirement. At the upper endpoint one uses the preceding phase, rather than imposing the wrong one-sided pressure on all winners there.

The circumradius argument now begins with the required contradiction assumption `R_max>=L_n`; its support inequality is consequently justified. The moving-center explanation at the eighth knot preserves a double zero at the **true** radius, with the mass slack treated separately. An unshifted absolute perturbation bound at a decimal radius would not suffice; it is not what the current explanation uses. Earlier knot modules retain the same obligation.

The phase-six report had an older pending checkpoint while this review was in progress. The preserved unaltered V072 log now has exit zero and the report has been reconciled to all 265 comparisons. I read that completion status only; I did not re-certify its signs.

## 4. The strict contact, pressure graph and positive tube weights

In the main labels `main`, `root`, `rdiff`, `pressurebracket` and `surplus`:

- The hazards are increasing and bi-Lipschitz on the working compact mass interval. The root `D(x,b)=1/h` exists for every point of the completed pressure graph; the construction initially proves `x<1/b`, and the later scalar lower-pressure input is correctly needed for the stronger `x<b`.
- Parametrization by `t=v+b` handles jumps and the singular continuous part of pressure. On the vertical part `dot x>=0` and `dot r<=0`; on a positive mass interval of deficit the diagnostic rank decreases strictly. Almost-everywhere differentiation alone would be inadequate, but the manuscript supplies the extra argument.
- If the half values differ, the lower end of the common hazard interval has positive actual pressure and candidate pressure tending to zero. Thus it cannot be the positive maximum. This is the valid bypass of the unknown half equality.
- At a maximizing knot every actual minimizer pressure lies strictly between the two cylinder pressures. Equality with a side pressure would force constancy on a nonempty deficit interval. This handles corners, not merely smooth profiles.
- `w<tau_8` gives `k>=9`; `r<n` and `k<r<k+1` give integer `n>=k+1`. These are properties of the same core used in every subsequent test.
- The pressure-sphere densities satisfy `P_k>P_(k+1)` in the aperture supplied by the actual dimension bound. Hence the two tube weights are positive. The interior normal map may overcount, which gives the stated **lower** bound for its integral. Positivity of both weights is what makes that direction usable.
- At the actual mass `v`, the surplus is at least `(h-gamma)(v-w)>0`. Thus `E Y_K>1`. The finite comparisons must establish `E Y_K<=1` for this same pressure and these weights. Replacing `v` by the knot mass would lose the strict contradiction.

The current equality argument uses a strict tangent inequality even at v=w. See the article, Definition 7.3 and §§7.6–7.10, and the supplement, Lemma 5.4. The earlier derivation here concerns positive displacements only.

## 5. Exhaustion and the dimension-ten bridge

The selected pressure route covers `0<b<=.15`, `.15<b<=.18`, `.18<=b<=.20`, `.20<=b<=.22`, and `.22<=b<=.25`. The first branch is normalized for each `b>0` and positive nonround defect; it does not require an artificial minimum pressure, a bounded dimension, or limiting bodies at `b=0`. The endpoint `.25` is included before the cap starts at `b>.25`. Zero defects and zero variances are reduced to the round case before divisions in the low/high rank interfaces.

For `b>.25`, the ordinary dimension inequality gives `n<=62`, and the ordered scalar pressure bound gives `k<=16`. The cap argument excludes the actual core dimensions `51..62`, `50`, and `49`, leaving `n<=48`. It is not merely an existential claim that some unrelated counterexample can be found in dimension 48.

The four elementary refinements give exactly the supplement's ranges `n=10..34`, `11..38`, `12..42`, `13..46` for `k=9..12`; for `k=13..16` the ranges are `k+1..48`. Their counts are `25,28,31,34,35,34,33,32`, totaling 252. The low-rank tables, bounded high-rank table, and large-rank `k=16,n=28..48` table join at every integer without a gap. The analytic finite-to-continuous implications, including tiny/open faces and infinite tails, remain the cited module results rather than consequences of this count.

The exceptional `k=9,n=10` route is not circular if used as currently described. It proves prescribed dimension ten from the already established outer interval plus an ordinary width/maximum reduction and the separate rank-ten knot comparison. It must not invoke the final conditional profile theorem. Padding the actual dimension-free core then gives a **competitor**, so `I_infinity(v)>=I_10(v)>=J_10(v)>=J(v)`, contradicting its strict deficit. This does not assume that the global winning rank fits dimension ten or that a prescribed minimizer remains stable after padding.

For the large `16/17` range, the exact chord bound `.25341739` is retained at the V176 invocation rather than silently widened to `.25342`. The amended field is fixed globally, and the selector chooses one global option. The Gauss and mean credits are charged once in the displayed assembly. A region-by-region choice of different physical fields would be invalid, but is expressly excluded by the current field map.

## 6. Exact fixes before presenting an unconditional paper

1. **Add the closing theorem and dependency discharge.** The current front assembly has four premises; outer, pressure, cap and large-rank propositions also retain assumptions. Name the included lemma/proof/certificate family establishing each one, identify its accepted corrections, and conclude the formula. The final main theorem may then cite this theorem instead of assuming Chen's formula. The conditional contact theorem can remain as a reusable lemma.
2. **Include the full effective proof package.** Numerical identifiers collide, several original formulas were corrected, and some source names are unavailable. The package must contain the actual S051 proof, source-version map, repaired analytic comparisons and accepted checker versions. The original commit alone does not contain all later audit repairs. This is a reproducibility and proof-specification requirement, not a demand to repeat successful runs.
3. **Keep arithmetic trust explicit.** Some large-rank checks use the documented affine binary64 enclosure model; others use directed fixed-point or exact integer/rational arithmetic. Do not describe the entire result as verified by exact rational arithmetic. A source-bound finite check plus an inspected error model is the relevant claimed evidence, not an archived success sentence.
4. **Preserve distinct imported foundations.** The planar classification, ordinary regularity and width results are external/upstream dependencies. This interface review has not validated their full statements independently. In particular the dimension-ten route still uses the ordinary width foundation even though the initial dimension-free contact selection does not.
5. **Minor typesetting:** `lowk.tex` in `lk-opposed` has `quad Kq>J` after the comma; replace it by `\quad Kq>J`. This does not alter the argument.

Subject to those delivery steps and to the genuinely proved status of each named module, the interfaces reviewed here provide a coherent route to removing the dimension-free hypothesis. No new mathematical obstruction was found in this scoped read.
