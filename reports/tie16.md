# Tie 16/17 audit: effective n=17–48

**Owned audit completed and reconciled.** All eleven central/tail packages and all twelve exceptional-support programs for effective n=17–27 passed exact verification after the arithmetic repair below. The conditional frame/centering derivation passed 299 independent exact gates. R194a, B189/B204, G246 and R292/R292C also passed. No tie16-owned computation remains active.

Source ref: `base-edition`. Originals are in read-only `src/` or preserved in [replays/tie16](../replays/tie16/). [seal-status.json](../replays/tie16/seal-status.json) is the machine-readable result inventory; [inventory.json](../replays/tie16/inventory.json) records content hashes. The earlier provisional report is preserved only as history in the replay folder.

## Verdict and scope

The individual exclusions **k=16, effective n=17,...,27** pass this audit of their common moving-frame reduction, conditional matrix/centering estimates, domain joins and complete central/exceptional/tail scalar signs. They consume the contact-aperture and odd-spectral conclusions checked separately by the assigned readers. The [odd-input audit](16-odd.md) requires an explicit R282 correction, with unchanged downstream constants. The completed [aperture audit](16-aperture.md) supplies all n17–27 endpoint packets, including the sharper n22 Γ/F/Σ inputs and n27 V208 packet; those results are not inferred from our scalar successes. Its R185 printed-margin correction preserves positivity and all downstream bounds.

For **effective n=28,...,48**, R294's single-field integration and selector accounting are coherent conditional on its cited spatial and derivative inequalities. This report independently verifies the global selector and the named mean and final spatial certificates below. It does **not** upgrade other readers' incomplete or separately checked G/R/T invocations to a complete replay. Their exact status is in [large16](large16.md), [large16-deriv](large16-deriv.md), [large16-spatial](large16-spatial.md), [16-far](16-far.md) and [16-joins](16-joins.md).

Throughout, n is **effective dimension**, so d=n−1 is the tangent dimension. The hypotheses are an actual **strict positive maximizing T133 paired-hazard contact**, a smooth compact convex essential core, ordinary even stability and spare-line stability licensed by dimension-free minimization. The pressure enclosure is `.25083<b<.25342`; the tighter B183 chord is `.25083684<b<.25341739`. Nothing here proves an entire pressure interval, an arbitrary fixed-ambient minimizer assertion, equality classification, external acceptance or priority. The global contact/regularity/stability and rank-reduction foundations remain prerequisites.

## Exact range and completed certificates

Every row below has a completed central/tail replay and completed exceptional replay, using the same physical field and taper within that n. Counts include empty leaves discarded by a negative physical D upper bound; such leaves are not reported as positive signs at real points.

| n | exclusion | central/tail program | central boxes | tail pieces | exceptional program: rows / leaves |
|---:|---|---|---:|---:|---|
|17|B183|S98zzzb|80|1|V188: 4 / 978; V189: 2 / 67|
|18|B184|S98zzzc|157|2|V191: 9 / 2,260|
|19|B186 with B185|S98zzzd|184|3|V193: 30 / 10,590|
|20|B187|S98zzze|378|3|V195: 80 / 16,981|
|21|B188|S98zzzf|701|3|V197: 105 / 17,133|
|22|B191|S98zzzg|802|3|V199: 203 / 34,370|
|23|B192|S98zzzh|1,561|3|V201: 252 / 38,228|
|24|B195|S98zzzi|1,912|3|V203: 252 / 29,592|
|25|B198|S98zzzj|1,778|5|V205: 342 / 44,534|
|26|B202|S98zzzk|4,992|5|V207: 370 / **54,945**|
|27|B205|S98zzzl|4,619|5|V209: 370 / **103,710**|

The 2,019 exceptional rows cover 353,388 leaves in this completed audit. All exact A/Schur signs exceed the relevant programmed threshold. Central count lists and exact tail minima for n19–27 match fetched upstream outputs. The n17/n18 counts and minima match their printed proofs. [central-summary.json](../replays/tie16/central-summary.json) stores exact tail values.

V207 has four fewer leaves than the archived 54,949: this is a newly verified exact partition, **not a claim of archival byte identity**. Its minimum A is approximately `.0007405740905419724` and its minimum Schur sign `.00001000619730013654`. V209 has 103,710 leaves, minimum A approximately `.0007305035546831508` and minimum Schur sign `.00001000337472680658`. Exact fractions are in the per-row records. These decimals are displays; acceptance used exact rationals.

The final records are [V207-partition-complete.out](../replays/tie16/V207-partition-complete.out), [V209-partition-complete.out](../replays/tie16/V209-partition-complete.out), and each `V207-partitions/` or `V209-partitions/` directory's `verified.jsonl`, 370 compressed split trees and proposal hashes. The original partial direct runs remain preserved and are not counted as completed replays.

## Arithmetic defect, repair and independent validation

The original Fraction programs are not uniformly exact as advertised. For example, `max(0, rational_expression,...)/2` becomes the float `0.0` when integer zero wins. The float then propagates into a sign. The original V188 accepts one such leaf at

`L=[1/2,17/32], p=[3569/3200,901/800], U=1/2, V=0`,

with a float Schur value about `.02149387818`. [float_branch_diagnostic.replay.out](../replays/tie16/float_branch_diagnostic.replay.out) records that concrete acceptance. [float_branch_exact_recheck.out](../replays/tie16/float_branch_exact_recheck.out) independently checks the same leaf with exact fractions and obtains a positive result.

[prepare_exact.py](../replays/tie16/prepare_exact.py) and [exact_backend.py](../replays/tie16/exact_backend.py) preserve originals, parse decimal constants through `Fraction(str(...))`, use FLINT `fmpq`, and make every division exact even when both operands are integers. The central/exceptional programs were rerun with this repair. Their inequalities and physical fields were not altered.

The largest two adaptive searches used [partition_replay.py](../replays/tie16/partition_replay.py). Floating arithmetic proposes only the binary subdivision tree and algebraic parameters. The verifier reconstructs every initial endpoint and midpoint exactly, checks each choice against the original exact allowed-parameter list, and evaluates the original reduced inequality with exact arithmetic. A failed proposal falls back to the original exact recursion. Both completed 370-row runs had **zero fallback**. The first 64 V207 and 62 V209 rows byte-match their prior direct exact outputs. No floating proposal certifies a sign.

[seal_results.py](../replays/tie16/seal_results.py) subsequently verified all expected indices, tree coverage, row/leaf counts, positive exact stored margins, empty error logs, and the 299 exact frame-gate margins. This artifact validation supplements the completed mathematical replay; it does not replace it.

[degree_checks.py](../replays/tie16/degree_checks.py) independently checked all fourteen tail-formula cases, keeping the radical-majorant constant symbolic and both coefficient branches for j/k/l. After exact cancellation, the actual polynomial degrees are (12,7) for b/c/d and (12,8) for e–l, within the scripts' interpolation spaces. No unaccounted higher-degree tail term is hidden by finite interpolation. The positive clearing factor for finite L justifies the compactification s=1/L; s=0 is included in the polynomial check.

The original n17 tail program only printed its minimum; the owned copy asserts positivity. The original B204 programs printed several trial caps; the owned cap-only copies assert the required coefficient signs and negative-alpha condition, preserving originals as `.original.py`.

## Analytic reduction, frame and centering

The proof-facing rederivation is [frame-analysis.md](../replays/tie16/frame-analysis.md), with [frame_checks.py](../replays/tie16/frame_checks.py) and its [299 exact positive margins](../replays/tie16/frame_checks.replay.out). It checks:

- The exact S98zo/S98zr moving-frame identity, normal-column cancellation, ground-state expansion and signed ordinary-test price. Only the algebra is reused from the earlier pressure package; its earlier numerical bounds are not transplanted.
- Coordinate and reciprocal moments, including V194's tighter C<.07671 rather than the insufficient relaxation 6w; the directional fluctuation inequality with its correlated negative term.
- V190–208 direct/inverse and centered bounds without assuming M,N commute. The corrected V200 identity retains the rightmost D⁻¹; its normal variance pays the commutator. All quoted quartic coefficient roundings and global minima pass exact checks.
- V206/V208 shifted pencils and the distinction between full and projected radii. V209 requires full radius 1.505 in its tangential square, while projected radius 1.490 is used only for the projected column. V204/V207/V209 retain and spend the tangential energy after the normal-row completion, not a second copy of that energy.
- The numerical-range sector estimate for paired projected columns, used only with coefficients of like sign.
- Convexity and drift imply ξ≥0. The two signed means share one radial receipt. Keeping the coupled D_*B⁴ and, for n27, J₀(u₂)²/u₂ proves the centering budgets. Every support coefficient is bounded over its entire physical domain, not sampled at a few points.

In these moving-frame papers B=b/a and L=a²(|position|²−E|position|²). R294 instead uses B=ab and different moment notation. Local U,V,j,χ choose pointwise algebraic completions; they are not differentiated fields. The variable spectral multiplier is global and has continuous derivative at L=0. All taper joins use the a.e. level-set convention.

The central factorization is undivided at L=z=0. Its residual is nonnegative there; strictness in the integrated contradiction comes from the smaller centering price and E L²>0 at a nonspherical positive contact. A centered sphere cannot be a strict deficit against the cylinder envelope.

### Recovered V188/V189 prose

The recovered [V188](../src/V188-N17-EXCEPTIONAL-DISPLACEMENT.md) and [V189](../src/V189-N17-LOW-SUPPORT.md) printed derivations were read and matched to the actual original/repaired programs. [V188189-reading.md](../replays/tie16/V188189-reading.md) records the algebra, endpoint signs, denominator controls and support exhaustiveness. [V188189-text-check.py](../replays/tie16/V188189-text-check.py) checks the numerical gates and Schur rescaling exactly.

V188 covers 1/2≤L≤1 over the full physical support; R>.087 and τ>.211 justify c=.85,d=.082 before expansion. V189 covers p≤.82,L≤1/2 with L>−.94. The required adverse term is **C-hat/p**, not C-hat, after multiplying the Schur inequality by p². Both recovered prose and the replayed programs include that correction. Together with S98zzzb's central and L≥1 tail pieces these exhaust n17's domain. No additional gap was found in the recovered texts.

## Selector, means and final spatial patches

| certificate | verified scope | completed result |
|---|---|---|
|R194a.cpp|actual k16 global moment selector|all six rows, 88,258 visits / 44,132 terminal boxes; least second-price margin 11155/10¹⁰|
|B189-mean.py|unchanged common f, Ef<.515|12 exact Bernstein tests; minimum >.01244588608|
|B204-high2.py|a/b∈[.79,.87], Ef<.511 without small-ratio restriction|16 exact tests; minimum >.00785803771|
|B204-low2.py|same y window plus L/T≤.390, Ef<.509|16 exact tests; minimum >.00246539801|
|G246-replay.py + G243-data|.38≤x≤.50,z≥.77,0<s≤2.4,n≥27|12,715 visits / 7,177 terminal boxes; minimum 72/27,300,000|
|R292.py + R290-data|.50≤x≤.74,z≥.65,0<s≤2.4,n≥27|5,410 visits / 3,090 terminal boxes; minimum 11/27,300,000|
|R292C.py|claimed support geometry ceilings|all exact polynomial signs pass|

R194a's lowest p strip, index −1 beginning .317, is included. The choice between selectors is global. B204's unconditional .511 is valid on .201≤a≤.21820 for the entire pressure enclosure; its conditional .509 is not silently substituted. G246/R292 pay both selector prices, the true reset, one dilation receipt and the stated clipping cost. Their narrower a ceiling .22039 uses n≥27; R294 uses them only for n≥28 after the individual exclusions.

G246/R292 use the **un-cleared** denominator `28−(1/15)/(.00288(1+s))` directly. They do not share the missing-(1+s) defect found in B197/B199's cleared dual-price programs. The companion [16-far](16-far.md) audit supplies the required corrected dual programs, whose exact tests pass. B190-tail and B197-uplift-40 were explicitly transferred to that reader; they are not claimed as tie16-owned replays.

## R294 integration and remaining implication

R294 uses one physical field, one clipped regression, one ordinary dilation allowance and one unweighted Gauss identity. Combining (294.1), the full derivative bound and both pointwise prices gives

`4(1−EY) ≥ E[Wi+.003 D_x+.006 K]−.2401 Λ`, for i=0,1.

R194a's first option allows dropping the last two nonnegative terms; its second retains them. Hence EY≤1, contradicting T133's strict EY>1. The strictness is at that final positive-contact step; no requirement of strict positivity at every local spherical zero is needed. The .012G and .03475G pieces may not be spent again after using their sum .04675G.

Use amended T207 §§1,4,5, not T207-h22 or its earlier open-sector table. Keep the .25 support origin, the nonempty gap between 1/√15 and .25820, V176's persistent angular primitive, T201's disjoint height wedge, Rank R202's short tent, and Transport T202's ramp with the constant plateau after 2.65. R202-low uses R201.cpp and its actual 167 command rows; a same-number Python file or Hour-20 output is not interchangeable.

**No local proof or numerical item owned here remains pending.** The exact full k16 conclusion remains conditional on the shared global/contact foundations and completion/assembly of the separately owned large-n spatial and derivative packages. Their current reports must be used, rather than this report's success counts, to decide whether the full n28–48 chain is closed. This review changes no accepted claim, submission or publication state.
