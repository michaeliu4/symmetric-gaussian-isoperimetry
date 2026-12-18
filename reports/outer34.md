# Outer ranks three and four — completed independent audit

Target: the **effective** cylinder phases k=3 and k=4 in S094 and S098, starting from S080. Here effective core rank is n and tangent dimension is d=n−1. Source commit: `base-edition`. Work is owned under `../replays/outer34/`; `src/` and other audits are unchanged. The fetched-source provenance file contains exact Git blob SHA values and URLs; all 36 fetched originals were compared with their Git blob hashes. One connector-added terminal newline was removed where necessary. Original mathematics was not altered.

**Final scoped verdict: PASS.** Starting from S080 and the shared geometric/variational prerequisites identified below, the complete k=3 and k=4 arc implications in S094 and S098 pass this audit: all required effective ranks, pressure strips, finite angular and spectral signs, nonuniform support joins, exact lower-knot transfers and endpoint classifications are covered. The local checks found no unresolved mathematical gap and required no change to the original proof sources. All 29 jobs in the two owned queues finished with exit 0; additional independently reconstructed aperture/support checks and final interface checks also passed. Earlier audit-code failures were repaired and preserved, as described below. No replay remains running.

This is a verification of the two assigned phases, conditional on the separately audited S080 starting phase and common attainment/regularity/local-BV/comparison lemmas. It is not an acceptance of the entire prescribed-value theorem, formal verification, external refereeing or priority assessment.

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

Shared foundations (G029 regularity/finite attainment, S051 local BV comparison, S059 exterior/rank monotonicity, S053 edge monotonicity, ordinary covariance and Loewner identities) are separate audited prerequisites. The completed [long-pole report](longpole.md) verifies R075/R077/R079/R090. The completed [independent aperture/support report](outer34-aperture.md) verifies the reconstruction handoff described below. This report does not infer these foundations from the success of scalar certificates.

## Completed exact replay ledger

All scripts and logs named here are in `../replays/outer34/` unless another directory is shown. `run-status.json` records 21 completed jobs, `followup-status.json` eight; every exit code is zero. The report was reconciled with the completed log counts, including all spectral loops before radial loops. The final supplements also completed with exit 0. Integer/rational signs decide the results; decimal minima are diagnostic displays.

| Package | Completed scope | Evidence |
|---|---|---|
| V059 | Two pressure strips; 3,528 cubic rows each | `V059-adapted.py.out` |
| V061 | 35,136 + 31,232 cubic rows; 128 structural double-zero ordinates in each strip | `V061-independent.py.out` |
| V062 | 8,280 cubic rows | `V062-rational-sign-replay-1.py.out` |
| V063 | Seven short/long-pole cases; 28,704 cubics | `V063-rational-sign-replay-2.py.out` |
| V064 | Nine n8/n9 strips; 57,120 cubics | `V064-rational-sign-replay-2.py.out` |
| T093 / T094 / T095 | 10 / 14 / 18 complete pressure rows, respectively | `T093-rational-sign-replay.py.out`, corresponding T094/T095 logs |
| S083 | All 10 strips for n10–14 | `S083-rational-sign-replay-1.js.out` |
| G077 | Six middle-pressure strips, nine S084/S088 short-support rows | `G077-rational-sign-replay-1.js.out` |
| S089 | Six cost strips, three supporting-radius rows at both pressure ends | `S089-rational-sign-replay-1.js.out` |
| G076 | n15,n16: 5,330 Bernstein coefficients each | `../ten/aperture/G076-independent.py.out` |
| V065 | Five rank-five long-pole rows; 70 polynomial endpoint tests and AM–GM budgets | `V065-replay-1.py.out` |
| V066 | True-knot/seed checks plus all 47,600 cubics, 22,426 needed discriminants and 128 structural double zeros | Both `V066-rational-sign-replay-1.py.out` and `-2.py.out` |
| V067 / V069 | Seven coupled spectral tests and seven angular rows in each package | Corresponding `.py.out` logs |
| S097 chi4 | All 24 rows, eight each for n7,n8,n9 | `S097-chi4-ranks-seven-nine-replay.py.out` |
| G085 / G087 / G088 / G089 / G090 | All 11 / 13 / 16 / 5 / 8 angular rows | Corresponding `-rational-sign-replay.py.out` logs |
| R096 / R099–100 | All 32 unshifted and 48 shifted spectral-price rows | `R096-rational-covariance-price-replay.py.out`, `R099-rational-shifted-price-replay.py.out` |
| R094 / S095 | Seven adverse-support and twelve short-support rows, with explicit exact sign guards | `R094-strict.js.out`, `S095-rational-support-replay.js.out` |

No observed zero or negative unused eta diagnostic is a failure: G085 and the signed-drift variants allow eta of either sign. The required v signs are tested separately. T094's minimum terminal coefficient is 3.89385263508e−8; T095's is 2.42111973584e−8. V061's ordinary discriminant minima are >2.29305299019e−16 and >2.14224735871e−16, with exact special zeros handled separately. These are explicit positive reserves, not floating estimates of a zero condition.

### Independently reconstructed inputs and final coverage closure

The second auditor `dimten` read and ran five new reconstructions in its own directory, with the results and original failure history in [outer34-aperture.md](outer34-aperture.md). Its completed scope includes all 31 full-arc pressure floors, all 19 upper-knot floors, the two monotone edge tests, all twelve mass cutoffs, true adjacent knots and additional T/V pressure interfaces; all 18 R093 circumradius gates; both G076 signed-support packages and all their seeds/Taylor/tail bounds; all 44 R080–R088 long-support table rows with exact table matching; S081's unconditional and angular tests; S082, S084, R089 and R092 supports; and all 42 T093–95 spectral prices. None of those spectral prices was silently inferred from its separate radial replay. Their minimum affine-price reserves are respectively >2.0383635461e−7, >2.0552723551e−7 and >2.0232333699e−7.

The 44 long-support tables exclude R082's two prose-only R79a supplements. They are **not needed** here: V059 uses R085 through b=.667, R082's original first row on [.667,.692], then R080's first row on [.692,.697]. No artificial pressure gap is bridged with the untested .6665 extension. Likewise the other prose supplement at [.70,.71] belongs to the earlier disk phase.

Two isolated covariance shortcuts **are** needed: R080 n7 at b≥.646 and S083 n14 at b≥.489. These were reconstructed in `final_interfaces.py`, not assumed from the 44-row table pass. Their quartic constant minima are >.00781007169 and >.00964895131; the resulting bounds are L<9, 3−Eq<2.326 for n7, and L<16 for n14.

The G085/G087 radial checkers consume, but do not prove, their row-dependent y*, U* and R bounds. `final_interfaces.py` separately reconstructs all **24** covariance quartics and checks R²y*>n+1 and the exact U* inequality against the original 11+13 source-table rows. It also proves R094's separate n16,b=.44,L=18.4 preliminary radius gate (minimum >.00097557510394), and the S095 convex pressure-majorant endpoints and adverse-curvature bounds. Every one passes.

`final_calibrations.py` closes the remaining benchmark constants: the exact chi3 tangent values at .6176348, .628, .630 and .638; both V059 W3 envelope endpoints and W3''>.28; the 3<−j3'' and 3<−j4''<3.30 bounds on the complete comparison intervals; S097's base tangent constants; V060/V066 normalized knot c/omega bounds and the strict V060 slope gain; and V062–64 replacement Taylor reserves. It loads interval definitions only and does not rerun earlier main queues.

The true-knot geometric transfers were checked separately from the polynomial signs. V061's weighted translation and V066's dilation about h preserve the exact diagonal value and derivative cancellations. Coefficient absolute sums on their stated complex polydisks give the displayed crude Q and derivative bounds. The Fourier/Taylor errors and the Cauchy transfer remain below the explicitly subtracted positive reserve. A rounded knot alone would not justify this conclusion. Both source irrational-knot brackets, including the small density differences, have exact outward enclosures.

## Source identity, arithmetic engines and preserved repairs

`provenance.json` records 36 fetched originals, all rechecked against their pinned Git blob hashes. When an entry point became an execution variant, its `archive_file` field identifies the unchanged source. Shared `src/` files and other auditors' files were read-only. `completed-manifest.json` records the owned files' SHA-256 values. The interrupted progress report is retained as `outer34-progress-before-closeout.md`; its earlier pending statuses are superseded by this completed report.

V059 was reconstructed from the V057 polynomial engine with **V059's own** two coefficient arrays, envelope, curvature refund, degree and radial domain. V061 was reconstructed directly from V060 Q and V061's coefficient arrays, including the two angular subintervals and reversed radial cell. `independent-witness-table-match.json` verifies every 68 V059 and 62 V061 witness integer against the source.

For runtime only, later exact jobs used GMP and native FLINT polynomial arithmetic. Originals and all execution variants are preserved and listed in `exact-backend-changes.json`. The G090/V067/V069 radial transform changes coefficients by a positive same-index factor that cancels exactly; original spectral matrices and every sign assertion remain. A completed G088 row was reproduced byte for byte before the new jobs ran (`flint-overlap-validation.json`).

The separate univariate native ring adapter used by V059/V061/V062–64 was independently checked against explicit Python-rational SymPy through degree168, plus an independent Fraction-list oracle with 90 polynomial and 1,352 exact-coefficient comparisons. Its narrow API matches all six audited consumers; zero-degree and sparse-default differences outside that use are documented in `../ten/ring-backend-validation.md`. V066 completed with its original SymPy/GMP execution. All Bernstein/discriminant code and sign thresholds remained unchanged.

The audit fixed only reconstruction/verification machinery, preserving failure records:

1. A deliberately coarse 21/50 upper bound for e³/50 was too loose to reproduce V066's 5.1e−20 Taylor display. Certifying e³<20.1 and using 201/500 resolves it; the source e³/50 was correct.
2. T093/T094 store table literals inside `For.iter`, not a top-level `ROWS` assignment. The AST-only extractor was corrected and now asserts exactly 10,14,18 rows before checking the unchanged >1.9e−7 thresholds.
3. A final table parser initially counted eight G085 columns as nine. It failed before numerical work, was corrected to the actual 8/7-column source tables, and all 24 gates then passed. The first failure is retained in `final_interfaces.initial-reader.out`.
4. Original R088/G077 and some support engines converted/printed their exact minima before the final status. Owned variants retain exact rational decisions or add direct BigInt sign guards. This strengthens verification without changing witnesses or tolerances.

## Working status and conclusion

The assigned S080→S094→S098 chain now passes, with the full effective-rank contact union and exact lower-knot classifications needed to establish the next onset. Thus the verified local assembly gives I_infinity=j3 on [tau34,tau23], then I_infinity=j4 on [tau45,tau34], their stated interior uniqueness and endpoint cylinder ties, and the rank-five onset from S051. The restriction to prescribed dimensions follows where the winning cylinder fits; no arbitrary fixed-dimensional minimizer was padded.

No locally required file or arithmetic gate remains missing, and no original proof correction was required. The conclusion continues to rely on S080 and the explicitly listed shared analytic foundations; those separate reports must be retained in any full-theorem verification package. This private audit changes no accepted claim, publication or repository state.
