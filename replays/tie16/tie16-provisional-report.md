# Tie 16/17 audit (effective n=17–48)

Audit owner: tie16. Original source ref: `base-edition`. Read-only source packet: `../src/`. Owned originals, repairs and live transcripts: `../replays/tie16/`. This report is provisional while the serial replay queue runs; the final replay table will be appended below.

## Verdict and exact scope

The proposed range is **k=16, effective n=17,18,...,48**, hence tangent dimensions d=16,...,47. These are actual **strict positive maximizing T133 paired-hazard contacts**, not arbitrary stationary hypersurfaces and not arbitrary fixed-ambient-dimensional minimizers. All rows assume a smooth compact convex essential core, ordinary even stability and the spare-line stability licensed by dimension-free minimization. The pressure enclosure used in the scripts is `.25083 < b < .25342` (the tighter chord in B183 is `.25083684 < b < .25341739`). Global contact reduction, convexity/regularity, chord identification, moment apertures and spectral inputs remain dependencies outside the local scalar replays.

I have found a concrete defect in the literal claim that the Python moving-frame certificates use exact rational arithmetic: integer-valued zero branches divided by integers produce binary64 zeros, which then propagate into sign calculations. The owned repair converts every division to exact rational division, with FLINT `fmpq` arithmetic and exact decimal parsing via `Fraction`. The repair changes neither polynomial, interval, subdivision rule nor geometric field. A completed repaired replay is needed before calling these sign checks exact. Original files are preserved. The original V209 run was stopped after a partial transcript; a first FLINT adaptation caught the unintended float at the second base row, and is preserved as a failed diagnostic.

The R294 integrated assembly and its sector map are coherent **conditional on their cited local estimates**. This audit does not treat the map itself as a replay of all its premises. No unrestricted pressure interval, new ambient theorem, equality classification or proof acceptance follows from this report.

## Dimension and certificate map

| effective n | exclusion note | central and tail scalar proof | exceptional supports |
|---:|---|---|---|
|17|B183|S98zzzb, moving-frame input S98zzza|V188 and corrected V189|
|18|B184|S98zzzc|V191, frame V190|
|19|B186 (with B185)|S98zzzd|V193, frame V192|
|20|B187|S98zzze|V195, frame V194|
|21|B188|S98zzzf|V197, frame V196|
|22|B191|S98zzzg|V199, frame V198|
|23|B192|S98zzzh|V201, corrected frame V200|
|24|B195|S98zzzi|V203, frame V202|
|25|B198|S98zzzj|V205, tangential completion V204|
|26|B202|S98zzzk|V207, frame V206|
|27|B205|S98zzzl|V209, frame V208|
|28–48|R294 and amended T207 §§1,4,5|common-field spatial ledger|G213–246, R290–293, B189–204 and derivative sectors named in T207|

**Notation warning:** the moving-frame papers S98zzzb–l use `B=b/a`, `epsilon=a²`, and `L=epsilon*(|position|²-E|position|²)`. R294 uses `B=ab`, `q=|A|²`, and a different inverse-moment notation. These cannot be combined as if B or L were the same variable. The seam within each dimension uses one fixed moving frame, taper and spectral split; local U,V,j and chi choices are algebraic square completions, not changes of the differentiated field.

## Analytical checks performed

1. **Moving-frame signs and strictness.** Read S98zzzb's actual common-field reduction before the summary B183. The central factorization uses `z=z1*(p-r)` and `h=-t1*z`, so it does not divide by a displacement at the spherical point. Positive central quadratic coefficients yield a nonnegative pointwise sign there, not strict pointwise positivity at zero. Strictness in the integrated argument comes from centering cost strictly below the charged constant times `E L²`, with `E L²>0` at a nonspherical positive contact. A centered sphere cannot be a strict deficit against the cylinder envelope.
2. **New energy is accounted for.** S98zzzg/h use `E m²|∇H0|² = E|∇(m H0)|² + E(m Dm)|H0|²` with the variable spectral multiplier; the lower-mode projection uses Young once. The derivative of `m` is continuous at L=0, so no distributional term is omitted. For n27, `1-.35 L_-²` stays positive on the physical range. The numerical spectral fractions themselves are inherited inputs.
3. **Matrix correction.** Checked the amended V200 resolvent identity `K-K0=(I-tK0) R D^{-1}=(I-N-t Delta)D^{-1}R D^{-1}`; both right-hand inverses are required. The retained normal variance pays the commutator loss. The frame estimate still depends on R284/R280/R276 and the earlier moment interpolation.
4. **Tangential column.** V204's inequality follows by completing `(R/D)|A-Q|²` with `T=chi*R/(R-chi D)`; the normal and tangential components of the same Q use a common norm budget. V207 completes the position-direction tensor in the remaining tangential column. V209 applies that completion first and shifts the remaining vector before its second square; it does not simply spend the original column twice. Its full-radius 1.505 is distinct from projected radius 1.490.
5. **R294 integration.** From (294.1), derivative bound `E Kcal >= .006 E K + .04675 E G`, and (294.2), ordinary dilation gives `4(1-EY)>=E[Wi+.003 D_x+.006K]-.2401 Lambda` for both i. R194a chooses one option on the whole boundary. In the W0 branch the two nonnegative addends may be dropped; W1 retains them. Thus the conclusion EY<=1 is valid conditional on those inputs. The only needed strictness is T133's EY>1. There is one Gauss identity, one clipped regression and one ordinary dilation allowance, not an extra .012G or .03475G credit.
6. **R194a logic and arithmetic implementation.** Read its global moment normalization and both price tests. The first test contradicts failure of W0; the second directly supplies the other integrated alternative. It does not select the cheaper price pointwise on the surface. The missing lowest p strip is included in the corrected source (index -1, `.317` to `.38`). The C++ arithmetic uses directed 1e-10 fixed-point intervals, signed 128-bit products, exact correction of square-root seeds and checked positive denominators. Replay still required below.
7. **Final field and seams.** Use amended T207, not T207-h22 or its initial open-sector table. The actual moving shoulder starts at .25820, strictly above `1/sqrt(15)`; the support origin remains .25. Keep V176's angular primitive after its height lift ends. Both different pressure additions are required: Rank R202's short tent and Transport T202's ramp with its constant plateau after s=2.65. Rank's tent improves the undifferentiated score because delta<0 on its support; this says nothing by itself about its derivative. T201's height wedge is disjoint from V176. B197's uplift sidecars pay the plateau on the far tail. Local field values match on joins; weak derivatives use the a.e. equality-set convention.
8. **R294 range.** R292/G246 allow n>=27, so their restriction to n=28–48 is legitimate. Their a ceiling `.22039` uses d>=26; it is not an unrestricted n18–48 bound. R294's actual use is after n27 has been separately excluded.
9. **G246/R292 numerical method.** Read the integer axis-chord verifier. The spike's derivative `(3T-R)*(T-R)` is the derivative of the defining cleared moment formula and is positive on its bracket. Products use wide fallback before int64 overflow. Curvature errors and corner values must use the same box recipe; branch changes at .201/.21820, support thresholds and radius cuts matter. G243/R290 carrier data remain analytic premises even when their derivative bounds are checked inside these replays.

## Outstanding limitations

A complete independent k16 proof still requires verification of the inherited aperture, spectral and Jacobi inputs, and all G/R/T spatial and singleton/distinct derivative certificates in the R294/T207 map. This task is replaying the eleven central/tail and twelve exceptional moving-frame programs, the global R194a selector, the critical G246/R292 closure, and representative mean/far-tail signs. It is **not** silently certifying the remaining hundreds of derivative invocations by reading their recorded success counts. In particular R202-low requires R201.cpp plus its 167 exact argument rows, not an unrelated R202.py or the old Hour-20 R202.out.

## Replay results

Pending serial queue. See `V209-exact.replay.out`, `batch.log`, individual `.replay.out/.err` files. `prepare_exact.py` and `exact_backend.py` record the repair. A final inventory and table will distinguish completion, failure and remaining dependencies.

### Completed critical selector replay

`R194a.cpp`: **PASS**, literal source compiled with `c++ -std=c++20 -O3`, no fast-math flags. All six transcript rows match the published table exactly, including index -1. Total 88,258 visits, 44,132 terminal boxes (6,329 infeasible, 1,788 first-price, 36,015 second-price); least second-price margin is `11155 / 10^10 = 0.0000011155`. This is an exact directed-integer replay of the reduced scalar implications. It does not independently prove the geometric moment identities in R192–194/R276–277. Transcript: `R194a.replay.out`; runtime and exit code: `priority.log`.

### Completed mean certificates

| script | scope | exact coefficient tests | least coefficient |
|---|---|---:|---:|
|B189-mean.py|same global f, `Ef<.515`|12|0.012445886082776383|
|B204-high2.py (owned cap-only assertion)|`a/b∈[.79,.87]`, `Ef<.511`, no small-ratio assumption|16|0.007858037719683329|
|B204-low2.py (owned cap-only assertion)|same y window plus `L/T≤.390`, `Ef<.509`|16|0.002465398012248511|

All passed with exact rational Bernstein coefficients. The printed decimals summarize exact positives, not tolerance tests. The upstream B204 scripts print several trial caps without asserting the desired one; the owned copies retain the original files as `.original.py`, select only the stated cap and add exact positive-coefficient and negative-alpha assertions. For R292/G246 the `.511` mean is justified on `.201≤a≤.21820`, since the entire pressure range then gives `.79≤a/b≤.87`. The conditional `.509` cap is not substituted there.

### Completed final middle-angle certificate

`G246-replay.py G243-data.md`: **PASS**, 12,715 visits, 7,177 terminal boxes, minimum 72 directed units of `1/27300000`. This exactly reproduces the published combinatorial counts and clearance. It certifies the reduced spatial inequality for `.38≤x≤.50`, `z≥.77`, `0<s≤2.40`, effective n=27–48 under G244/R292 and the common T175/T189 fields; R294 only uses n=28–48. Both selector upper prices, true reset and single dilation credit are included. The supplied G243 carrier-data construction and R293 projection bounds remain premises, not consequences of this replay. Source arithmetic has integer outward products and overflow fallback; no tolerance acceptance was used.

### Completed adjacent high-support certificate

`R292.py R290-data.md`: **PASS**, 5,410 visits, 3,090 terminal boxes, minimum 11 directed units of `1/27300000`, matching the archived values. Domain: `.50≤x≤.74`, `z≥.65`, `0<s≤2.40`, actual k16 contact with n=27–48. This verifies the supplied reduced scalar polynomial/radical comparison, including both selector prices, true reset, single dilation reserve and clipping switch at s=1.95. R290/R291 carrier construction, R292K projection enhancement, moment geometry and frame/derivative lemmas remain hypotheses. A positive replay is not proof of those hypotheses.

### Completed low-dimensional moving-frame signs (after exact-arithmetic repair)

| effective n | central/tail replay | exceptional replay | result |
|---:|---|---|---|
|17|S98zzzb-exact: 12+68 central boxes; tail minimum `70630431219621/10240000000000000000000>0`|V188-exact: 4 rows, 978 leaves; V189-exact: 2 rows, 49+18 leaves|PASS, matching claimed counts|
|18|S98zzzc-exact: 31+80+46 central boxes; two exact tail minima >3.12865e-9 and >3.08824e-7|V191-exact: 9 rows, 2,260 leaves|PASS, matching stated sector/count information|

These exact scalar replays remove the floating-zero defect for the indicated programs. They retain the analytic dependencies identified above; they are not independent reproofs of R273/R275 or all earlier geometric estimates. The n17 tail sidecar originally printed its minimum without asserting positivity; the owned exact copy explicitly asserts it. The finite/central and exceptional domains use the same taper and field in each n. At the noncompact tail endpoint the substitution is `s=1/L`; zero is included for the cleared polynomial and finite positive L follows by the positive clearing factor.

`R292C.py`: PASS, all rational geometry-cap polynomials. Its supplementary a=.22296 row and later affine tiers are harmless tests outside the main R292 n≥27 range; they do not extend the n range or physical field.

### Independent tail interpolation-degree verification

`degree_checks.py`: **PASS**, 14 symbolic cases covering S98zzzb through S98zzzl and both coefficient branches for j/k/l. It extracts only each original `value(s,p)` function, independently cancels its denominators with exact SymPy arithmetic, keeps the radical-majorant constant C symbolic, proves the remaining denominator independent of s,p, and measures the numerator degrees. Actual degrees are (12,7) for b/c/d and (12,8) for e–l, within the scripts' (14,9) or (14,10) interpolation spaces. Thus these finite value-interpolation steps do not silently alias a higher-degree tail term. This verifies the algebraic interpolation premise, not the preceding geometric lower bound.

### All central/tail moving-frame certificates completed

Every S98zzzb–l exact replay passed. By effective dimension n=17,...,27 respectively, the central-box totals are:

`80, 157, 184, 378, 701, 802, 1561, 1912, 1778, 4992, 4619`.

The corresponding numbers of positive tail polynomial pieces are:

`1, 2, 3, 3, 3, 3, 3, 3, 5, 5, 5`.

For n19–27, each list of central counts and each exact rational tail minimum was compared directly with its fetched upstream `.out` and matched. n17/n18 match the proof's counts and exact/minimum bounds. `central-summary.json` stores all totals and exact tail minima. This completes the central and unbounded-tail scalar portions for these dimensions; an exceptional-support program is still needed for each full local closure.

`V193-exact.py` (n19): PASS, 30 rows, 10,590 leaves, least A `> .0405457241` and least Schur sign `> .0001053767976`, consistent with the threshold and archival count. This uses the correct pressure-coupled n19 frame, not the n18 constants.

Further repaired exceptional-support passes: V195 (n20), 80 rows / 16,981 leaves; V197 (n21), 105 rows / 17,133 leaves; V199 (n22), 203 rows / 34,370 leaves. All required A and Schur signs were strictly above their programmed exact thresholds, with the archival counts reproduced. n21 uses the delayed taper and the B≥1.056 far-tail correction; the new scalar signs do not validate the earlier invalid B=1 tail shortcut.

### Conditional matrix and centering derivation completed

The independent derivation is in `replays/tie16/frame-analysis.md`, with **275 exact directed-rational gates** in `frame_checks.py` / `frame_checks.replay.out`. It covers the n17 predecessor and V190–208: reciprocal/coordinate moments, noncommuting direct and inverse bounds, the corrected resolvent and its retained variance, full versus projected shifted norms, numerical-range coupling, and centering budgets for n17–27. The signed-mean algebra and its one radial receipt were rederived, including a uniform bound over the whole physical support region. These checks use no floating comparison to decide a sign.

Separate `16-odd` review supplies all quoted spectral consumer constants after correcting R282's missing u₀² factor in its precursor polynomial. The aperture prerequisites are being independently audited by `16-aperture`; its n26/27 endpoint packet agrees with the frame inputs. These inputs remain distinct from the conditional matrix lemmas.

Exceptional replays additionally completed: V201 (n23), 252 rows / 38,228 leaves; V203 (n24), 252 / 29,592; V205 (n25), 342 / 44,534. All match archival counts and pass the exact sign thresholds.

The n26/n27 direct adaptive runs are being supplemented by an exact split-tree verifier (`partition_replay.py`). Floating arithmetic only proposes binary subdivisions and algebraic parameters; the verifier recreates the complete box partition from exact original endpoints and rechecks each leaf using the audited exact scalar function. Every proposed parameter must occur in the source's exact allowed list. Any mismatch or failed leaf is proved by the original exact recursive routine. V207's first ten rows byte-match the direct exact run, with 2,126 exact leaves and zero fallback. No floating proposal is accepted as a sign certificate.
