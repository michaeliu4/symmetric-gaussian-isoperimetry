# Outer ranks three and four — independent audit in progress

Target: the **effective** cylinder phases k=3 and k=4 in S094 and S098, starting from S080. Here effective core rank is n and tangent dimension is d=n−1. Source commit: `base-edition`. Work is owned under `../replays/outer34/`; `src/` and other audits are unchanged. The fetched-source provenance file contains exact Git blob SHA values and URLs; all 34 fetched originals were compared with their Git blob hashes. One connector-added terminal newline was removed where necessary. Original mathematics was not altered.

**Current verdict: incomplete; do not promote either full arc as verified from this report.** The structural angular transfers below have been independently rederived, and the completed exact runs listed in `run-status.json` provide real additional evidence. A substantial sequential replay remains active. No numerical counterexample has yet been obtained. A source's statement that its own checks passed is not counted as this audit's result.

## Shortest complete route and exact coverage

A useful simplification is to apply G074's last-deficit argument directly from the S080 rank-three onset. The final contact union below covers the whole [tau34,tau23] arc; S087/S090 are historical intermediate inductions rather than extra logical requirements once this union is established. In particular S089 covers [.630,tau23], so its earlier S085 table is redundant. Equality at the upper knot is inherited from S080, not obtained by imposing the lower branch's pressure bound on every upper-knot winner.

### Rank-three branch, k=3

Mass range `[tau34,tau23]`, tau34=.617634846697151..., tau23=.646213726671989... . At equality contacts the hypotheses are P=j3(m) and 0<b≤b3(m). G074 caps n at 16; S059 excludes n<3 and makes n=3 round.

| n | Required contact exclusion | Exact range or join |
|---|---|---|
|4|V060/V061 + V059|V061 m∈[tau34,.628], b∈[.57659,.615]∪[.615,.638]; V059 II excludes b≥.638 without requiring its .628 mass floor; V059 covers [.628,tau23], b∈[.609,.638]∪[.638,.697]. V061 preserves only the true round lower-knot equality.|
|5|V063 + V062 + T093|m∈[tau34,.628], [.628,.638], [.638,tau23]. V063's short/long-pole alternatives overlap at their radius thresholds; the long-pole q correction is never used in the short branch.|
|6,7|T095 + T094 + T093|m∈[tau34,.630], [.630,.638], [.638,tau23]. T095 has 18 strips and lower b=.542,.5309, respectively.|
|8,9|V064 + S089|m∈[tau34,.630] and [.630,tau23]. V064 has nine strips, upper b=.646 for n8 and .633 for n9. S089 has six strips, ending .667 and .633.|
|10|S083 + G077|b∈[.507,.530] ∪ [.530,.560] ∪ [.560,.570] ∪ [.570,.604]. G077 contains six closed middle strips, including [.545,.5475] and [.5475,.550].|
|11–14|S083|n11 [.502,.530]∪[.530,.550]∪[.550,.578]; n12 [.497,.530]∪[.530,.555]; n13 [.493,.535]; n14 [.489,.517].|
|15,16|G076|n15 [.486,.500]; n16 [.483,.486].|
|≥17|G074 + S053 edge monotonicity|Single edge hazard at n17, then monotonicity; this is not finite sampling of larger n.|

The union endpoints are genuinely closed. The upper b endpoints for n≥8 either exceed 2/sqrt(n+1) or exceed the allowed b3 pressure, except n15 where .500 is the exact edge. At m=tau34 the n4 round ball survives; it must survive for the induction to k=4.

### Rank-four branch, k=4

Mass range `[tau45,tau34]`, tau45=.60058488662869... . The exact rank-four onset comes from S094's lower-knot classification and S051. G084 gives 5≤n≤22 and b≤b4(tau34)<.577. Low/same n are handled by S059.

| n | Complete package |
|---|---|
|5|V066, five strips [.5015,.515], [.515,.523], [.523,.540], [.540,.557], [.557,.577]; first two preserve the exact sphere at tau45.|
|6|V069 seven strips [.487,.490], [.490,.500], [.500,.510], [.510,.515], [.515,.526], [.526,.550], [.550,.577].|
|7–9|S097 **chi4**; 24 strips, eight per rank, starting .476/.467/.4595 and ending .577. This is not S097 chi8.|
|10|G088 b∈[.4533,.455]∪[.455,.470], then V067 seven strips through .577.|
|11|G088 [.4478,.455], then G090 six strips through .577.|
|12|G088 [.4431,.455], G090 [.455,.470]∪[.470,.490], G089 [.490,.500]∪[.500,.520]∪[.520,.5548].|
|13|G088 [.4389,.448]∪[.448,.455] and [.490,.500]∪[.500,.520]∪[.520,.5346]; G089 fills [.455,.470]∪[.470,.490].|
|14|G088 six strips from .4352 to .5164.|
|15|G087 shoulders and G088 [.455,.470].|
|16|G087 eight strips.|
|17–22|G085 eleven strips.|
|≥23|G084 + S053 edge monotonicity.|

The price/support rows must be matched to these strips. In particular S095 requires r≤22 and cannot automatically be used for n21,22 with the weaker G085 radii 22.2,22.7; G085 instead uses R092's rank-independent support bounds. At n6, V069's h=2.08 and 2.00 use R094 (internal R95), not the weaker S095 h=2.06 and 1.99. V064's h=1.65 rows have M≤10; its n9 row with M=10.4 uses the unconditional h=1.58. T095 n7 rows with M=11 use unconditional S086 support clauses.

## Analytical checks actually made here

1. Radial projection: for L=r rho_n(r), E_sigma f=P E[uf/L], E_sigma(F_n(r)−a)=m−a, and |grad_sigma r|²=r²(r²−u²)/u². With the scaled V060/V066 L and W, the factor is P/c. Thus the normalized and unnormalized angular inequalities are not interchangeable without c.
2. Even angular gap: subtract Var(phi−W) from the gap 2n to obtain the V062/V064 numerator. V060/V066 replace the centering term phi−W by phi−CW; the extra right side is 2n(2C−1)omega². The strict slope difference at each adjacent knot and −j_k''>3 pay this cost.
3. Mixed drift: −L div_gamma([Y+(r−u)eta]X/L) equals M(Y)+(r−u)M(eta)+eta G(A(X,X)/G−1/r). The signed support identity is E[v(uq−H)−v' A(X,X)/r]=0. In contrast G085/T095 use the self-adjoint version with **+u D_gamma v**. These are different expansions and were kept separate.
4. Curvature polygons: q/H²≥K²+(1−K)²/(d−1). The lower tangents give V060's four vertices for d=3, V066's for d=4, and the three/four vertices in T095/S097. If the eta coefficient is signed, K=1 cannot be discarded. Nonnegative v is needed for replacing q by its lower bound. G085 correctly does not require eta≥0.
5. Cubic majorant: J3=G/u+r(u−h)(r−u)(u−z)²/(hz²u)≥G/u. The apparent reciprocal cancels, leaving a cubic. This allows the negative angular gradient and reciprocal square terms to be weakened in the correct direction. It is valid only on the supplied h≤u≤r domain.
6. Fourth-harmonic split: the n+4 factors in G088/G089/T095 come from the eigenvalues 2n and 4(n+2). Centering W gives variance rather than a second moment. The mixed observable in R099–100 cancels the bT term exactly and produces (T−zeta M)^circ; no sign assumption on that shifted matrix is justified or used.
7. Coupled pricing: in T095, replacement of P by .529 is legitimate **after averaging**, since p0+p1 U≥a≥0. There is no pointwise claim p0+p1 u≥0. S097's extra .00029 accounts for the nonzero constant harmonic; G089's mismatch inequality instead projects away the constant.
8. Gauge: R101a/V069 follows by pairing with a degree-two harmonic and integration by parts for B−grad Psi. Weighted Cauchy produces the stated denominator 1−mu and the 2n/mu gradient term. The remaining pressure-square contribution is concave; only u(k+L ell v)(b1−b0)²/4 must be charged for the positive quadratic piece.
9. True knots: V061 and V066 need the exact double zero on the radial diagonal. Merely rounding a knot would not prove the contact result. Their formulas cancel Q(R,R) and its diagonal first derivative for every pressure/omega/vertex. The anchor shifts must be performed with R, beta, p, C, d, L and W all varied consistently. V061 uses translation; V066 uses a dilation about h. The weighted Taylor/Cauchy budgets are still distinct from the rational coefficient check.
10. Assembly: from a last deficit the limiting equality core has b≤b_k(m*) by variation toward the exact right branch. S051 excludes approaching deficits only in a common finite padded dimension and its strict spectral window. Endpoint classification is needed to obtain the next open onset; a value-only verification cannot silently omit it.

Shared foundations (G029 regularity/finite attainment, S051 local BV comparison, S059 exterior/rank monotonicity, S053 edge monotonicity, ordinary covariance and Loewner identities) remain covered by the other audit lanes. `spectral` additionally owns the R075/R077/R079/R090 long-pole derivations.

## Replays and new reconstructions

`run-status.json` and `followup-status.json` are the machine-readable list of **finished** jobs, including exit codes and seconds. A growing `.out` is partial until the exit code is recorded. Every exact job is sequential on one CPU; the second runner waits for the first queue to finish.

Completed at this checkpoint:

- `V066-rational-sign-replay-1.py`: true 4/5 knot, source Gaussian/CDF seeds, three shifted mass anchors; exit 0.
- `V063-rational-sign-replay-1.py`: Gaussian/CDF seeds, two anchors and lower hazard; exit 0.
- `V064-rational-sign-replay-1.py`: scalar seeds and anchors; exit 0.
- `G085-rational-sign-replay.py`: all 11 strips, n17–22; exit 0. Minimum needed endpoint coefficient >2.01466559078e−5; negative-discriminant magnitude >1.22613341187e−7. The negative eta diagnostic in n22 is permissible.
- `G087-rational-sign-replay.py`: full rank16 and rank15 shoulders; exit 0. Source rows' exact angular positivity assertions and nonnegative v passed.

New scripts written for missing/redundant pieces, not yet claimed passed:

- `independent_apertures.py`: new integer interval implementation for G074/G084 hazard floors, cutoff masses, knots, radius windows and round separations; independently constructs the 18 R093 circumradius polynomials. Directed integer arithmetic, not floating numerical sampling.
- `G076-independent.py`: direct reconstruction of both effective n15,16 signed-support polynomials, covariance quartics and degree64 signs from the note.
- `V061-independent.py`: direct reconstruction of V060 Q using the V061 coefficient arrays, both angular subintervals, pressure/omega/curvature corners, Taylor envelopes, and exact special double-zero rows.
- `V059-adapted.py`: uses the sibling V057 replay's exact polynomial engine with V059's two rows, degree48, extended Gaussian cells, chi3 pressure envelope and kappa refund. The V057 data and its original mass envelope are not reused.
- `support-all-strict.js`: expands 44 R080–R088 row tables. The original R088 helper reported rational minima as floats before comparing vv with its loss; this copy retains rational pairs for every decision. Includes R081's low-U and R087's n6 split explicitly. Exact file/row mapping is in `support-all-locators.json`.
- `R094-strict.js`: adds explicit positivity assertions to the support engine's returned sign minima. The original computes the minima but only prints them.

The running first queue also contains G088–G090, V067/V069, V066's coefficient part, V062/V063/V064 coefficient parts, T095, S097 chi4, S083, G077, S089 and the short-support scripts. The waiting second queue adds the new constructions, R096, all 48 R099–100 shifted prices, V065, and T093/T094. Full completion and inspection of each failure or success are still required.

## Remaining limitations

The current evidence does **not** yet establish either S094 or S098. Outstanding work is execution plus checking the unexecuted finite/analytic transfer inputs, especially both exact-knot coefficient packages, every nonuniform short-support row, the long-pole shared prerequisites, and the remaining angular/spectral signs. No claim acceptance, publication is part of this audit.

### Subsequent preparation

The finite short-support gap is now concretely scripted. `S081-independent.py` rebuilds the eight unconditional and two uniform-1.58 endpoint tests. `S081-S082-S084-independent.py` rebuilds the three h=1.65 angular rows, eight physical-normal rows, six moderate-pressure f=z rows, and eight R092 rows including their a/s and a' sign hypotheses. The common G070 polynomial engine was shared by `outer1` and copied as `g070_engine.py`; S084's signed formula was independently expanded here. These jobs are queued after the existing queues, not yet credited as passes. Three runner sessions can exist, but two are waiting and only one exact replay consumes a CPU.

The shared `spectral` lane reports completed independent analytic reconstruction and exact R075/R077/R079/R090 replays; consult `reports/longpole.md` for its evidence and precise coverage. This removes the shared long-pole derivation as an unresolved issue here, subject to that report, while this lane's downstream row arithmetic remains in its own queue.

### Later checkpoint

G088 completed all 16 strips with exit 0 (970.9 seconds under current host contention); n14/15 and the listed n10–13 subranges passed the exact angular, v and degree tests. G089 is next in the same sequential queue.

Parent reassigned the five new aperture/support reconstructions to `dimten` for independent reading and execution in `replays/ten/aperture/`, reporting to `reports/outer34-aperture.md`. They were removed from this lane's waiting queues before that execution begins. The stopped processes were waiting runners, not active replay jobs. The retained second queue has eight jobs: R099, R096, R094-strict, V065, V059, V061, T093 and T094. The exact new-script handoff is recorded in `handoff-aperture.json`.

Future Python jobs now use the exact GMP integer/rational backend supplied and validated by `outer56` (`gmpy2 2.3.2`, local vendor folder). Active originals were left running. The finite arithmetic and assertions are unchanged; `exact-backend-changes.json` records every execution variant and preserved original. For fetched scripts whose entry point became a GMP variant, `provenance.json` now uses `archive_file` to locate the byte-preserved source. SymPy execution variants set its exact GMP rational backend before importing it. These are execution changes, not weaker tolerances or changed witnesses.

G089 subsequently completed all five strips with exit 0. G090's FLINT adapter first reproduced the completed G088 first-row diagnostic **byte for byte**, recorded in `flint-overlap-validation.json`, before checking any new rows. The adapter retains original spectral matrices and transforms radial Bernstein coefficients by a positive same-index factor that cancels exactly in every numerator/denominator ratio. No assertion is removed. V067 and V069 additionally execute their separate spectral `check` loops before their radial `verify` loops.

G090 and V067 have now completed with exit 0; V067 ran all seven separate coupled spectral-price checks and all seven radial/angular rows. Together G085/G087/G088/G089/G090/V067 finish the final angular packages for effective n10–22 on the rank-four arc, conditional on their separately audited aperture/price/support inputs. V069 is in progress.

`dimten` found and corrected one **audit reconstruction** overestimate: I replaced e^3/50 by 21/50 in the V066 Taylor bound, which gives 5.103786205e−20 and narrowly fails the desired 5.1e−20 bound. The source uses e^3/50 and has no such defect. The corrected reconstruction certifies e^3<20.1 by a positive exponential series with its remainder, then uses 201/500. The pre-correction file is retained as `independent_apertures.pre-taylor-fix.py`; the independent run retains its original failure. Completed aperture/seed checks are not repeated just to erase that history. `dimten` also reports all 44 strict long-pole rows, G076's two exact signed-transport packages, and S081 unconditional supports passed, with its final evidence to be recorded in `reports/outer34-aperture.md`.

Further analytical checks: the T093–95 tensor-price argument is valid on the complete eigenvalue interval. The lower root F_b decreases with b, the stated node margins force each shape-tensor eigenvalue above ell0, and F'' increases there. Its Taylor divided difference at tau=.6 is therefore a uniform lower quadratic coefficient through the discriminant endpoint by continuity. Summing yields the displayed affine cap minus (U−U*)²/n. The independently checked price slacks exceed 1.9e−7 for all 42 rows.

V065's signed long-pole argument was also checked beyond its polynomial signs. The rolling bound is first made monotone in the actual L down to L*, and only then weakened to the .12 support intercept; it does not require .12<1/(9.3−b). The opposite-sign sector retains its favorable coordinate sign, uses s≥|sz| and u≤L−2|sz|, and its quartic positivity follows by the stated two quadratic allocations. Thus the q substitution depends on the sign of its coefficient, not on coordinate reflection symmetry.

The true-knot analytic budgets were checked independently as well. For V061, coefficient absolute sums on |s|<2 give |Y|,|eta|<10^6 and |Y'|,|eta'|<10^7; the displayed v and phi sums satisfy their much smaller bounds. With Re r≥1.55, Re u≥1.50 and |r|,|u|<9, direct substitution gives |Q| far below 10^15. Cauchy at radius .05 yields the claimed mixed/second-diagonal derivative bounds below 10^20. Translation to R0 preserves the diagonal double zero and has error ≤10^−10[(r−R)^2+(r−u)], inside the 1/50000 reserve.

For V066, the maximum |Y|/|eta| coefficient is below 39, so the corresponding |s|<2 sums are below 10^6 and derivative sums below 10^7. The actual phi coefficient sums are <24 even at |s|=2; v and v' satisfy the displayed 1400/8000 bounds. Direct substitution on the stated lambda/r0/u0 polydisk fits inside 10^14. At the real domain the combined L,W sensitivities are below 10^7. The Fourier remainder correction described above supplies the seed/Taylor reserve. The dilation about h preserves both zero conditions; the Cauchy change is <10^−8 T0 and T≤1.001 T0, leaving the claimed 10^−5 T bound. These checks do not substitute for the still-required exact coefficient signs.
