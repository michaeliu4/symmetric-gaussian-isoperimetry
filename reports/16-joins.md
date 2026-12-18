# k=16: B196 derivative and B201–B203 join audit

Source snapshot: `base-edition`. Date: 2026-12-17. Owned evidence: `replays/tie14/joins/`. **Completed verdict: conditional local PASS, with one harmless printed-bound correction.** Every fresh C++ replay passed and matched all archived non-clock fields; all additional exact-rational interface checks passed after correcting the overly strong printed p* bound described below. No source, field, seed domain, sign test or proof budget was changed.

## Scope and numbering

`B201.md` is the combined **B201–B203 upper-angle derivative-join note**. The file `B202.md` is a different, effective-dimension-26 moving-frame exclusion and is not part of this join task.

All these tests use the actual strict positive 16/17 T133 contact, its smooth compact convex essential core and existing geometric/stability inputs. They prove specified local derivative inequalities for the common T175/T189/T202 field; they do not by themselves supply spatial inequalities or integrated exclusion. The dimension-dependent inputs here are d≤47, n=d+1≤48 and x≥1/√47>.14; the common pressure window is .25083<b<.25342, .14<a<.25, and M=da²<1.302 with its available affine improvements.

## Complete local coverage map

| Program | Exact local sector |
|---|---|
| B196-pure | s≥1.32; z≥z₀(x)=.93+.03τ(x); every tested slot, with pure geometry forcing every slot t<.72. 187 angular/slot seeds. |
| B196-mixed | s≥1.32; z<z₀(x); z≥.745 for x≤.38, z≥.65 for x≥.38; tested singleton t≥.50, with physical cap t<.97. 98 seeds. Includes the all-distinct coefficient for spectra with such a slot. |
| B201-pure | 1.14≤s≤1.32, x≥.38, z≥.96; every slot. 55 seeds. Joins B196-pure at 1.32. |
| B201-high | 1.14≤s≤1.32, x≥.38; mixed support .65≤z≤.96 for t≥.50, and .65≤z≤.925 for t≤.50. 30 radial/slot outputs (seven pressure-ratio boxes each). |
| B203-high-small | 1.32≤s≤2.40, x≥.38, .65≤z≤.925, t≤.50. 20 radial/slot outputs. Large slots for these radii are already B196-mixed. |
| B201-seam | 1.14≤s≤1.32, x≥.38, .925≤z≤.96, t≤.50. Eight archived argument rows. |
| B203-seam | 1.32≤s≤2.40, x≥.38, .925≤z≤.96, t≤.50. Fourteen archived argument rows. |

The local union is every support and singleton slot for x≥.38, z≥.65, 1.14≤s≤2.40. B196 additionally handles all pure supports and its stated large-slot mixed region out to infinity. The remaining low-angle/low-support/small-slot and spatial regions belong to other packages. No claim about those regions is made here.

The apparent B201-high upper slot cutoff .94 creates no gap: the sharper physical support bound z≤at+√(M−a²)√(1−t²), increasing in a≤.25 and decreasing for t≥.94, is already <.65 at a=.25,M=1.302,t=.94. The independent rational script checks this by squaring the positive difference. Thus its [.50,.94] large-slot seeds cover every admissible large slot in that sector. B196's .97 cap is a deliberately weaker global relaxation.

## Analytic interfaces checked

The unsigned .035K price implies the signed budget because .006+.04675(.62)=.034985<.035. B196 explicitly debits the surviving angular primitive by .006375K for x≤1/√15; the derivative vanishes above that angle. Its height lift and short radial corrections vanish for s≥1.32. This is one common Gauss budget, not an extra scalar payment.

The actual support shoulder is .25820, not .25 or 1/√15. B196-mixed's angular seed groups activate τ′ exactly on [.25820,.38]; its separate enclosure of 3(−D_f′) crosses the true 1/√15 and .30 kinks. The pure checker retains inactive older expressions multiplied by zero for these radii; they do not change its current field. The actual D_f enclosure is the new pressure enclosure in B196.

All B201/B203 regions have x≥.38 and hence z₀=.96. The T176 skew is zero from s=1.14 onward, and the wedge/height lift is inactive. U_z=0. The neutral U_s=.027 is subtracted in both the radial coefficient (as zU_s) and support cross coefficient (as U_s), exactly for 1.18<s<1.55. B201-high splits at 1.18; B203-high splits at 1.55. The seam argument lists also align with those changes. Thus the early arm 1.14–1.18 is not silently treated as the later f/P arm.

The joining requirement is equality of the physical fields, not equality of their independent parameter partials. At z=z₀ the mixed blend has r=1, η=0 and matches the pure f,h,P. The possible jump in r_z is harmless for the Lipschitz chain rule: ∇(z−z₀)=0 a.e. on a positive-measure seam, while a transverse seam is negligible. The delays 1.015 and 1.18 in P₀ and the matching f-difference expressions preserve values at 1.18. B196's radial lists also include 1.36,1.44,1.55 and 2.65, so its ν changes, neutral-shift end and high-height derivative arm are covered one-sidedly. No numerical test on a clipped open band is being used to fill an untested physical boundary.

B201/B203 seam code keeps the actual blend coefficient C_a inside f₊=(1+C_a)/2 and f₋=(1−C_a)/2, then uses the fixed polarized support form C=ω=1. The identity (f₊l+Jd/2)²−(f₋l−Jd/2)²=C_a l²+Jld is exact for every real C_a; it does not divide by a potentially vanishing C_a. Both pressure-displacement endpoints are tested on each accepted geometry rectangle. Mid_high has independently checked the T204 cubature geometry bounds and this algebraic identity; its separate base replay was pending at handoff.

The seam's fixed geometry is t∈[0,.5], largest off-slot R∈[.34,.73], h∈[.069,.29], e=.96−z∈[0,.035], with x≤.5100000001. Mid_high confirmed the T204 completeness derivation: p≥.2171>45(.069)²; the cubic moment bound forces R≥.34; and 1≥h(z/a−h/4) excludes h≥.29. Its central-moment bound gives x≤.510. These are geometric reductions, not sampled assumptions.

The separate T202 P repair at x>.80 is inactive here by the support cap x<.80 for z≥.65. Full_cap independently replayed R292C giving x≤.794 for the actual n≥28 large-rank assembly. Early_high has now independently verified the stronger B197 cap x≤.793 for every 16≤d≤47: all 20 cap boxes/40 signs pass, smallest squared margin .004210839954113164, in `replays/earlyhigh/far/logs/B197-caps-only.out` and `reports/16-far.md`. This remains conditional on the common R195/R184 aperture inputs, as is the present derivative proof.

## Arithmetic and reproducibility

Seven original C++ programs are copied locally and compiled serially with `/usr/bin/c++ -std=c++20 -O3 -ffp-contract=off -Ishim`; no fast-math flag is used. The copied standard-header shim supplies the Linux-style bits header on this Mac. Compilation changes no proof expression.

B196 and B201-pure first regenerate their radial controls with the exact QQ/NumPy-object Python companions. The rational Bernstein controls are rounded outward to integer multiples of 10⁻⁹ before being read by the binary64 interval checker. The final exterior interval is unbounded: the polynomial variable s^(−1/10) reaches zero; the label 100 is a sentinel, not a radius cutoff. On that interval the 2.10 metric uses the global denominator .4678 rather than the sentinel's reciprocal.

The B196/pure checker uses explicit outward binary64 operations, while B201/B203-high use directed dyadic integer arithmetic with 128-bit products and integer verification of root/power proposals. Newton, floating power and tangent proposals are only proposals: the accepted inequalities are independently enclosed before use. The seam programs use affine forms with explicit rounding-error allowances and a 32-term binomial remainder. These are validated-numerics certificates under the stated arithmetic model, not formal verification.

The seam change after 1.32 uses s/2−1 instead of s−1, and rational-power brackets for 2^(−.7), 2^.18. A separate exact-rational `independent.py` reconstructs those constant brackets, a conservative Taylor remainder bound including endpoint padding, the all-distinct signed reserve, the additional support-hinge payment, the two delayed P₀ arms, the .2079/.367 barriers and the pure/mixed slot caps. Its final replay passed. It also independently checks the T203/T204 slot and angular caps, the .099 pure hinge sum, and the 2.10 clipping denominator.

Practical scale: 7 compilations, 3 radial generators, 187+98+55 pure/mixed seeds, 30+20 high-support outputs and 22 seam argument rows. Archived runs suggest millions of small geometry visits but modest CPU time; compilation and current shared-machine scheduling dominate wall time. All replays use one active checker process at a time. Original archived outputs are retained for count comparison, not accepted as fresh evidence.

## Completed results

| Checker | Seeds | Geometry visits | Maximum depth | Archived non-clock comparison |
|---|---:|---:|---:|---|
| B196-pure | 187 | 23,215 | 25 | exact match |
| B196-mixed | 98 | 166,366 | 30 | exact match |
| B201-pure | 55 | 17,319 | 19 | exact match |
| B201-high | 30 | 1,973,392 | 29 | exact match |
| B203-high-small | 20 | 5,712 | 9 | exact match |
| B201-seam | 8 | 104,574 | 23 | exact match |
| B203-seam | 14 | 191,596 | 21 | exact match |

Total: **412 seeds, 2,482,174 geometry visits**, plus the exact rational companion checks. The radial regenerations produce 36, 72 and 10 rows respectively for B196-pure, B196-mixed and B201-pure. All 37 build/generation/checker calls exited successfully. The three pure/mixed runs use `-1 3000000 35`; B196's default depth 21 would be too small, so the explicit depth argument matters. The high-support runs use `B201-high 0 0` and `B203-high 0 5`; seams use every line of the archived `.args` files.

The exact companion confirms the .4678 denominator has reserve .000018, and the unsigned-to-signed budget conversion has reserve .000015. It verifies both P₀ delays, the high-height lower bound and the full additional hinge charge through ν=1.225. Raw outputs and source hashes are in `status.json`, `summary.json`, `hashes.json`, `after.out`, and `FINAL.json` in the owned replay directory.

## Necessary printed correction and its scope

The independent rational root check disproved **T204 §1's printed statement p*(.925)<.729**. Its displayed formula, with A=.217 and M₀=1.302, gives

`p*(.925) = .729004588234745413885485918...`.

Replace that printed bound by **p*(.925)<.72901**, or simply **p*(.925)<.73**. The actual seam seeds use R≤.73 and the hinge proof uses values through .73, so this correction changes neither the checker domain nor any proof payment. The pure bound p*(.96)<.691 remains true (reserve >.0003407572). The angular caps .510/.452 and .099 pure hinge bound also pass independently. The original stricter failed diagnostic and its source are retained in `independent-first-failure.replay` and `independent-pre-rounding.py`; the corrected final helper SHA-256 is `e02b93d00233d6f1d33fd3030e8ffcf9fff0ebca3fde901f8dff86cfc6af42f1`.

No active owned process or replay blocker remains. The theorem-level dependencies are the common T175/T189/T202 field, T204 cubature/polarized reduction, R195/R184 aperture, signed Gauss budget and global selector/integration arguments owned by the other auditors. These local passes do not assert the spatial supplies or the full integrated 16/17 exclusion by themselves.
