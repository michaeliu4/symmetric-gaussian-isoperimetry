# Early low-dimensional contacts: independent audit

**Complete: all 11 assigned local exclusions pass conditionally after an exact-arithmetic repair.** The original zero selectors in four Python certificates can produce floats; corrected exact replays pass. No remaining local analytic gap was identified. The global/shared proof inputs remain explicit dependencies.

Audit date: 2026-12-17. Owner: `earlylow`. Sources are the assembly at commit `base-edition`, copied shared sources, and immutable originals listed in `../replays/earlylow/manifest.json`. This report is a review record, not a promotion of a claim. Final replay provenance is in `../replays/earlylow/final-status.json`; original scripts and new independent interface tests are retained in that directory.

## Scope and pair map

The dimension below is **effective** dimension `n=d+1`. All rows require an actual strict positive T133 contact on the indicated pressure chord, a smooth compact essential convex nonround core, and the stated global existence/regularity reduction. B243, B246 and B247 also require genuine dimension-free minimality to justify the spare Gaussian coordinate. B241 uses ordinary parity alone after its starting estimates.

| k | Effective n | Tangent d | Exclusion chain |
|---|---|---|---|
|9|11|10|B247: R333–337, T237, S99z|
|9|12|11|B247: same unified near-core field|
|9|13|12|B246: R234 → R332 → G286 → G287 → R236, with R235/G288|
|9|14|13|B243: S99w → R331|
|9|15|14|B241: S99u → R329|
|10|11|10|B247: R333–337, T237, S99z|
|10|12|11|B247: same unified near-core field|
|10|13|12|B247: same unified near-core field|
|10|14|13|B246: R234 → R332 → G286 → G287 → R236, with R235/G288|
|10|15|14|B243: S99w → R331|
|10|16|15|B241: S99u → R329|

No assertion here covers k=9,n=10 (B237), larger effective dimensions, other knots, or arbitrary fixed-ambient minimizers.

Notation changes are material: S99u/S99w/R236 use `B=ab`, `D=da^2+ab-1` and `L=Lambda/b^2`; the S99z moving field instead uses `B=b/a`, `D_*=da^2+ab-1`, centered radial `L=a^2(|y|^2-E|y|^2)` and pointwise `D=|a Pi y|^2`. They are not interchangeable variables.

## Analytic checks performed

### S99z's unified moving field

I read the universal identity in S98zo, (zr.3), the taper refactoring in S98zzzb, the signed two-mean centering argument S98zzzc §3 and S98zzzm, P.3–P.5, V244, V246/V246a, the near-core aperture R333–337/T237, and the sector arguments S99y, V247–248, T239/T239a. In particular I did not infer the universal field from finite output lines.

1. The common coefficients really are `(alpha,beta,sigma,rho)=(.85,.16,.90,.17)`, `eta=min(L_+^4/1.6^3,L_+)`, `lambda=.85` up to 1.6 and `2.176/L^2` afterwards, with the **same** `.021 L^2` centering debit everywhere. The constant spectral split precedes pointwise completion. Ordinary `phi` remains unshifted while the odd field receives the additive sigma shift. The radial first-moment credit occurs once in the centering account.
2. Independently differentiating `div_gamma(Pi y)=B(p-1)-L/epsilon`, `grad L·Pi y=2D`, and `grad(p-r)=a p^2 W` gives exactly V246.1, including both signed terms. The drift is not silently removed on the tail. Its derivative contribution there is favorable. The two taper functions are continuous and Lipschitz; level-set gradient zero a.e. handles their derivative joins. There is no interface measure, nor any need for the auxiliary algebraic witnesses to be continuous.
3. Differentiating `H0=Ky-nu/(ap)` gives `N=Pi K^T nu+W+gX` and `Pi grad(H0)X=Pi KX-p(W+gX)`. Also `P+nu/p=T+pKnu`, so with `Z=K^{-T}W`, both bilinear equalities in V246.2 follow from `K^T Z=W` and `W·nu=0`. These are exact, same-column constraints. Completing the graph and Young-completing the gradient in V244 are alternatives, never additive gains.
4. V246a's pressure endpoint argument is valid for the **uneliminated** scaled form. With tangent variables divided by `sqrt(D)` and normal components unscaled, its only nonlinear D term is a negative square times `D^2`; the rest is affine after `D_*=D-1-L+p^2`. Thus common endpoint witnesses imply interior PSD. This does not justify interpolating independently optimized Schur complements, and V248's code does not do that: it passes the same six parameters to both endpoints.
5. The V248 stable expansion agrees with the graph: `A_b=1.32-(w-rho)^2/(rho+f)` and the printed `cc=C+2psi` leave `+.30psi`; its `E` is `E_original+.85 psi^2 D` before the subsequent debit. The projected inverse and direct columns are not independently normalized. Both positive-definite column matrices and the final quadratic determinant are checked. The integer affine arithmetic encloses products, reciprocals and positive parts; floats choose a witness only, and exact integer guards accept it.
6. The sectors have no open seam: negative `L≤-.16`; central `[-.16,.25]` split at p=.95; positive `[.25,1.6]` split at p=.90,1.18,1.35; full `L≥1.6` tail. At `D=0`, `X=W=0`, and the original graph/continuity supplies the constant comparison. The stated p caps cover all physical points. The V248 pressure split at B=1.064 and 1.069 is correctly oriented. Its lower endpoint may be nonphysical; concavity requires only a larger interval, so this is harmless.
7. The near-core k=10 d=12 upper envelope is genuinely dominated by the k=9 d=11 envelope because `(12+B)*.32285^2 < (11+B)*.34098^2`. The inverse floor `.45>1/2.223`, shifted norm `.990+.025<1.050`, and the separate **twice projected inner product** `.2178` are used in the correct places. The tail and negative-branch constants do not mistake `.2178` for an individual norm bound.
8. I also checked the polar endpoint justification behind S99v/S99r/S98zzzj and the alternative V197 §1 comparison. In the ambient eigenbasis of `Q=K^T K`, the two costs use `gamma` and `1/gamma`, and the uncompleted component form is concave in gamma with the same Young parameter at both endpoints. V197's extra minimum is the consequence of one common payment for the projected linear term, not two additive savings. Its actual archived filename is `V197-N21-POLAR-SCHUR.md`, recovered and hash-verified locally. The negative-sector correction in S99y follows from `|iW-Z|^2 <= i^2|W|^2-|Z|^2`; its changed delta is propagated through every constrained-column occurrence.

A useful simplification is that the old R333 shifted-norm calculation is unnecessary for this final assembly: R336 already gives `||K-1.34I||<1.050+.035=1.085` at k=9 and `<.990+.010=1.000` at k=10. Both are stronger than the old `1.24` required in S99y. Use R335 for the raw norm and accretivity, R336 for this shift, and T237 for the projected pairing; these are simultaneous auxiliary bounds, not additional deductions from the field's energy.

### B241, B243 and B246 interfaces

S99u explicitly cancels the two support covariances in a single tilted support square. Only its ordinary parity formulas are used; it need not assume a spare line. The additional chi factor multiplies the first angular term, not the full residual. Its successive a bounds imply the next D ceilings, so the feedback is not circular. The final caps `.450/.418` are stronger than R329's `.490/.450` requests.

S99w makes the separate spare-line assumption explicit, inserts the angular projection into its actual Gram price, and uses the same tilted square and inverse endpoint. Its final `.448/.420` caps imply R331's `.510/.420`. The R329/R331/R332 pressure split uses **upper** bounds on lower pressure endpoints in deriving lower bounds on the exterior reference. The low-pressure pieces use their smaller physical D ceilings. Independent rational checks of all twelve final contradiction margins passed.

For B246 the intervals are, at k=9, `a≤.289`, `[.289,.291]`, `[.291,.29215]`, `[.29215,.296]`, `[.296,.302]`, `[.302,.33289]`; at k=10 they are `a≤.279`, `[.279,.280]`, `[.280,.2807]`, `[.2807,.284]`, `[.284,.29]`, `[.29,.31588]`. R234 supplies the needed w and L/D caps on each interval. Endpoint overlap is explicit. G286's global upper tangent follows from a single sign change against decreasing radial density, not an interpolation across untested q. G287's anisotropy identities are algebraically correct (including zero curvature slots); its `.031` angular price is used jointly with a tail allowance, not above s=1.8 in isolation. R236's first/fourth rows keep R235's derivative and trace remainder and pay G288's excess through the signed support covariance. The exact `D=(k+3)a^2+ab-1` is retained.

## Provenance corrections and limitations

- Bare `S98zzzb.md` is a broken shorthand link at the frozen commit. The actual source is `S98zzzb-WORKING-CENTERED-FRAME-SCALAR-REDUCTION.md`; similarly the exact signed-centering source is `S98zzzc-SIGNED-CENTERING-N18.md`. Both have been recovered with immutable provenance in the owned replay folder. This is a citation repair, not a missing mathematical argument.
- V246.md, V246a.md and T239a.py were initially absent from the filling shared directory and were fetched from the frozen commit, not substituted from a later version.
- R185/T133's pressure law, R216, R328's starting angular bounds, T213 and the T212/T222 spectral reduction, V231–233, T229–231 and the Codazzi compression foundation remain shared upstream prerequisites. This report checks their low-case use and specific updated inequalities; it does not claim to reconstruct the entire earlier geometric/stability theory from these local certificates.
- R329/331/332 and moment scripts include printed values without an assertion on every displayed table claim. Exit zero alone is therefore insufficient; output values must be compared with the claimed ceilings/floors. I compared their printed moment, slope, density, radial and shape margins with the stated thresholds; all are in the required direction. The original logs are retained.
- **Concrete arithmetic certification gap, with local repair:** original S99ya.py, V247.py, T239.py and T239a.py use `z0=max(0,...)/2`. If the maximum is zero, Python computes float `0.0`; subsequent Fraction arithmetic can become floating. Thus the unmodified scripts do not alone prove their advertised exact-arithmetic certification. The fmpq adaptation exposed this as a TypeError. Owned corrected copies use rational zeros and reject any Python-float accepted sign. They preserve the formulas and thresholds; S99ya/V247 additionally try a previous successful local witness first, with unchanged exact acceptance tests. The corrected full replays now pass, including explicit rejection of any Python-float acceptance value. See RATIONAL-BACKEND.md and retained pre-correction logs.

The separately authored `independent-interfaces.py` now passes its rational checks of all S99u/S99w feedback rows, all eight R234 apertures, R333's four normal feedback updates, R337's local improvement, V247 centering/seams, S99u's raw angular/covariance prices, and the **full** V230 half-reflection prices and twelve endpoint contradictions in R329/331/332. It brackets square roots at width 10^-30. In particular it reconstructs those prices from the formulas, rather than merely checking their rounded final table entries.

## Final verdict and replay evidence

**All eleven local exclusions in the pair table survive this audit, conditional on the shared upstream hypotheses listed above.** I found no remaining gap in their local analytic assembly after repairing the arithmetic certification issue. This does not independently certify the entire prescribed-value theorem or change accepted claims.

Twenty-eight completed replay/check jobs are pinned with script and log hashes in `final-status.json`. The computational failures in the historical driver records are explained by the two compatibility repairs below; the final corrected jobs all passed.

| Package | Completed checks and result |
|---|---|
|B241|`S99u.py`: all 28 final Bernstein signs; `R329.py`: all four moment/density/radial packages; independent feedback, covariance/angular prices and all four final half-reflection contradictions passed.|
|B243|`S99w-decimal.py`: six dual rectangles, nine signs each, plus covariance inputs; `S99w.js`: three angular minors (minima 1.74, 9.0828, .3978548); `R331.py` and independent full prices/final contradictions passed.|
|B246|`R332.py`, `G286-moments.py`, `G287-moments.py`, `G287-radial.py`, `G286-decimal.py` (20 signs), `G287-decimal.py` (20 signs), `R235.js` (three minors), `G288.py`, and `R236-decimal.py` (54 final signs plus input and quartic checks) passed. R236's six minimum normalized signs exceed .001332, .002169, .004350, .001624, .002109, .012531 as claimed.|
|B247 aperture|R333–336 and T237 companion scripts passed. `S99o0.py` reproduced all four spectral tables; the used rows are D=14 and 16. Independent checks also recovered R333's normal feedback, frame crossover, width, reciprocal and position-orthogonal gap estimates, R335's variance thresholds, raw frame norms and mixed fourth moments, and R337's endpoint cap.|
|B247 central/tail|`S99y.py`: 939 central leaves and 25 unbounded-tail Bernstein rectangles, least tail control 5.8937234178e-9. Independent large-support tail loss calculation leaves positive reserve .1064714.|
|B247 negative|Corrected exact `S99ya-warm.py`: all 38 base rectangles, 20,809 terminal leaves, min A .004244855 and final sign 1.01384098e-5.|
|B247 low support|Corrected exact `V247-warm.py`: all 50 base rectangles, 26,088 leaves, min A .2580519 and final sign 1.24848985e-5.|
|B247 middle|`V248.py`: all 18 rows, 7,105 leaves, max depth 18; least integer control 16603831 in units 2^-44.|
|B247 adjoining/high support|Corrected exact T239a and T239: 6,185 and 1,193 leaves, respectively, matching the original counts.|

The two warm-selector counts differ slightly from the unmodified advertised 20,812/26,093 because the first candidate is the previous certified witness. All original base domains, acceptance inequalities and thresholds remain unchanged, and all final sign decisions are rational. `summarize.py` verifies the complete base-row inventory and records counts in `replay-summary.json`. Do not use the interrupted pre-correction logs as certificates.

A second, separate repair was needed only for portability: installed SymPy delegates `QQ` to flint.fmpq, which rejects decimal strings. Original S99w/G286/G287/R236 therefore failed before checking any inequality. Their `-decimal.py` copies parse the same strings using `sympy.Rational` and then `QQ.convert`, retaining every coefficient exactly. These four corrected full replays passed.

For integration, replace the integer-zero selectors in original S99ya/V247/T239/T239a with rational zeros; standard-library portable fixes are the corresponding `-rational.py` files. Correct the broken shorthand source links. Keep the proof conditional on the global/shared foundations rather than calling this finite verification an unrestricted theorem proof.
