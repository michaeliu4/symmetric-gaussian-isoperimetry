# Independent audit: dimension and knot caps

Date: 2026-12-17. Scope: actual positive maximizing paired-hazard contacts, effective dimension, the upper knot index, and the four elementary dimension refinements. No accepted claim or manuscript was changed.

## Verdict

1. **Verified analytically:** for a smooth compact centrally symmetric convex Gaussian-stationary core with ordinary even volume-preserving stability, pressure `−b<0`, and effective dimension `n≥2`, `(n+1)b²≤4`. The proof below reconstructs Appendix B.1 directly. It does not require stability after padding. Finite attainment, convexity, smoothness, and the existence and pressure properties of the actual maximizing contact remain inputs.
2. **Verified conditional on the contact/envelope interface:** `b>1/4` implies `k≤16`. This follows from the exact 17/18 crossing enclosure and concavity of the ordered cylinder envelope. It needs none of the difficult B152 dimension-62 proof, S98s's global numerical pressure bound, or the strengthened cap 48.
3. **Verified:** under the contact lower pressure and rank bounds, the four caps at ties 9/10 through 12/13 are `34,38,42,46`. If the independently supplied global cap is 48, these remove exactly 32 of the stated 284 pairs, leaving 252.
4. **Verified reduced algebra, not independently completed geometric theorem:** the corrected trace substitutions, the eleven displayed inverse bootstraps, and the final R186/R188/R189 polynomial contradictions all pass an independent reconstruction in exact rational arithmetic. The weakest final gaps are respectively `0.00110466117925`, `0.000749719770214`, and `0.00117770174450`. The complete assertion that every actual contact with `b>1/4` has `n≤48` remains **conditional in this audit** on the upstream angular/regression/transport lemmas listed below. No contradictory final scalar inequality was found, but reproducing those inequalities is not an end-to-end verification of the cap.
5. The independently justified coarse cap above quarter pressure is `n≤62`. Do not print `n≤48` as established merely from Appendix B.1 or the fact that a counterexample can be padded into a stated ambient dimension.

The companion `cap.tex` contains a complete proof of the basic dimension inequality, the rank-16 consequence under its explicit envelope/contact hypotheses, and the four refinements. It does **not** disguise the uncompleted proof of 48 as an unconditional theorem.

## 1. Reconstructed geometric dimension bound

Write `E` for Gaussian surface probability on the essential compact factor, `u=x·ν`, `U=Eu`, `q=|A|²`, `Q=Eq`, and `d=n−1`. Extend the positive semidefinite shape operator by zero in the normal direction. Stationarity is `H=u−b`. The Jacobi operator is `L=Δ−xᵀ·∇+1+q`. Ordinary even stability means `−E(f Lf)≥0` for every even mean-zero scalar field.

Weighted integration by parts gives

`F:=E(x⊗ν)=EA+b E(ν⊗ν)` and `L((x·v)ν)=2Av+b(v·ν)ν`.

The first matrix is symmetric positive definite: `b>0`, and the Gauss map of a compact convex body supplies every normal direction, so `E(ν⊗ν)` is positive definite. Take a unit eigenvector `v`, with eigenvalue `t>0`, set `f=(x·v)ν`, and `s=E(v·ν)²`. Then `Ef=tv`, `E(f·Lf)=bt`, and `E(v·Lf)=2t−bs`. Each component of `f−tv` is even and mean-zero. Stability gives exactly

`0≤(3−Q)t²−bt(1+2s)`.

Dividing by `t` and summing over the full **ambient core** eigenbasis yields

`(n+2)b≤(3−Q)U`.                                                (1)

The support identity `Lu=2u−b` and stability of `u−U` give the sharper bound

`Q≤1−b/U−2 Var(u)/U²≤1−b/U`.

Cauchy applied to `H=u−b` gives `(U−b)²/d≤Q`. Since `U>b`, these imply `U(U−b)≤d`. Let `r` be the positive root of `r(r−b)=d`; hence `b<U≤r`. The function

`f(y)=y[3−(y−b)²/d]`

has `f''(y)=−(6y−4b)/d<0` on `[b,r]` and `f'(r)=b/r>0`. It is increasing on that entire interval. Equation (1) therefore gives

`(n+2)b≤f(U)≤f(r)=2r+b`.

Thus `b/r≤2/(n+1)`. Substitution into `b²=d(b/r)²/(1−b/r)` gives `(n+1)b²≤4`.

**Premises:** compact smooth convex core, symmetry, stationarity, and ordinary even stability. A fixed-dimensional stable core satisfying these hypotheses is enough; free-line tests are not used. Applying this to the dimension-free profile still requires the other team's finite-attainment/convexity reduction. The rank-one slab is handled separately by the contact aperture, not by a formula with `d=0`.

## 2. Corrected trace and variance estimates

With `a=1/U`, `y=a/b`, `B=ab`, `Q=1−B−b²L`, multiply (1) by `a`:

`(n+1)B≤2+b²L`.                                                 (2)

The exact variance is `V_A=E|A−aΠ|²=da²−1+B−b²L`. Multiplying (2) by `y` gives

`da²≤2y−B(2y−L)`,

and therefore

`V_A≤(2y−1)(1−B)−b²(1−y)L`.                                    (3)

This confirms R184a's correction; the superseded `3−y−L` expression must not be restored.

For `n≥N`, `b≥b0`, and the small `L` aperture in the cap notes, put `Y(L)=(2/b0²+L)/(N+1)`. In the stated `1/2≤y≤Y(L)<1` range the right side of (3) increases in `y` and decreases in `b²`. Substitution gives

`V_A≤1−N b0²Y+(N−1)b0²Y²`.

This is convex in `L`. The six affine ceilings used in R186–189 are thus certified by their two endpoint checks. The bound on `a` follows separately from `a≤[2/b+bL]/(n+1)` and the decreasing dependence on `b` on these apertures. One cannot infer it simply by multiplying the upper bound on `y` by a lower bound on `b`.

`independent-cap.py` checks these six ceilings and all eleven inverse-bootstrapping rows, reconstructing S98zzs (S.3), not importing the historical replay. For each inverse row it checks `(1−C)D(L)≥uV_A(L)+J L` at both endpoints and then the square of

`(1−P⁴)(1−PA)L−D(L) > (1−P⁴)PL sqrt(D(L)/g)`.

The left side is required positive before squaring. The resulting function `[(1−P⁴)(1−PA−P sqrt(D/g))L−D]` is concave because `L sqrt(D0+D1 L)` is convex (`D0,D1>0`). Positive endpoints therefore exclude the full closed interval, not just sampled values.

## 3. What the final cap certificates prove

The high-pressure Rank files are `R186.md`, `R188.md`, `R189.md`, with scripts `R186.py`, `R188.py`, `R189.py`. The files with titles containing `MEDIUM-PRESSURE` and the `R186-exact-replay.py`, `R188-exact-replay.py`, `R189-exact-replay.py` scripts belong to the older Reflection pressure lane and are **not the cap certificates**.

The dimension cases are exhaustive only as follows:

- `n≥51`: Appendix B.1 gives `b≤2/sqrt(52)<.278`. R186 treats ties 16/17 and 15/16 with its final quadratics; its last pressure row uses S98zzs §4 after the strengthened trace and bootstrap.
- `n=50`: `b≤2/sqrt(51)<.281`; R188 includes the permitted portions of 13/14 and 14/15 in its last row.
- `n=49`: `b≤2/sqrt(50)<.283`; R189 includes the same full final pressure range, not just a selected part of a knot chord.

The final R188/R189 comparisons have a parameter `u=CT/V∈[0,1]` and `ν∈[0,.275]`. Their polynomials are separately affine in `(u,ν)`, so checking all four corners suffices. Each corner is quadratic in the radial parameter `r`; a positive leading coefficient and `a−b²/(4c)>0` prove positivity for **all real r**, stronger than the required geometric range. R186 has the two `ν=0,.26` endpoints. Positivity of `D` must be checked before replacing `f1` by its lower bound; this has been independently checked.

| Rank note / row | minimum C | minimum D | minimum final gap |
|---|---:|---:|---:|
| R186, 16/17 | .9858033663 | .1124707876 | .00110466117 |
| R186, 15/16 | .7759646016 | .1307886437 | .00255169161 |
| R188, 16/17 | 1.0221535195 | .0977916063 | .00074971977 |
| R188, 15/16 | .8136189635 | .1244527813 | .00167655082 |
| R188, last | .7168467741 | .1648585415 | .01066638656 |
| R189, 16/17 | 1.0856034056 | .0918124156 | .00117770174 |
| R189, 15/16 | .8691078909 | .1197626379 | .00121597075 |
| R189, last | .7968094241 | .1709398801 | .01208597533 |

Decimals in this table are illustrative downward truncations; exact fractions and positive leading-coefficient decisions are in `independent-cap.json` and the script. No scan over surfaces is performed.

### Remaining geometric dependencies

The following are **proof obligations still outside the completed part of this audit**, not findings that the lemmas are false:

- R186 uses V117's signed identities and Jacobi inequalities; the R176 two-center angular/radial identities; S98zzs (including S98zzn, T134 and the corrected S80 input); S98zza/S98zzb/S98zy transport estimates; and R240's reference-radius monotonicity. The terminal 16/17 row additionally uses corrected S98zzo–r, R184 and **R184a**, S98zzt, and R265.
- R188 adds R187's full transported comparison, S98zzx's signed diamond, and R266 for the `.900` ratio on the 16/17 chord.
- R189 additionally uses R269's angular pairs `(3.2,2.079)` and `(9,5.562)`, the extension of R187 to `.283`, and R270's moving-radius derivative lower bound. Its cap-case `d=48` fits R269's `d≤50` hypothesis. The different angular pairs may be used for two separately necessary inequalities; this does not spend one budget twice.
- The R269 note specifies a polynomial leading-minor check but does not itself display the underlying matrices or all coefficients. Its G170/G173 dependencies and polynomial companion must be part of a fully reviewable cap proof. Similarly the narrow rank-16 regression route has its own nontrivial finite certificates. The short R186–189 scripts cannot certify either route.
- I checked S98zzx's algebra: the two positive forms give `|Z|+2|D|≤sqrt(Lj)` by Cauchy; choosing the coefficient `1/3` gives exactly the printed `4/3`, `1/4`, and negative `(T−BL)/3` combination. This supports the terminal comparison interface but does not replace validation of all curvature identities entering it.
- The small-curvature and pressure-chord assumptions are statements about **actual positive maximizing contacts**, not arbitrary stationary hypersurfaces. All free-line stability in those dependencies requires a genuine dimension-free winner.

Immediate source notes were retrieved from commit `base-edition` into `replays/cap/dependencies/`. Fetches under bare filenames `S80.md`, `S98s.md`, `B158.md`, `R27.md` returned 404; these references need their long filenames or original source mapping. This audit bypasses S80/R27 by the proof above and bypasses S98s/B158 for the `k≤16` claim by direct chi integral checks. The unresolved high-pressure dependency tree still needs a full source mapping.

## 4. Upper knot index without the B152 dimension argument

Assume the ordered adjacent cylinder envelope from the rank theorem, the contact pressure bracket `b_{k+1}(τk)<b<b_k(τk)`, and `b>1/4`. Because `τk≤τ17` for `k≥17` and the envelope `J` is concave, its right pressure is nondecreasing with mass. Hence

`b<b_k(τk)≤b_17(τ17)<.24568<1/4`,

a contradiction. The last strict inequality is certified directly by the chi integrals. It follows that `k≤16`. The lower index `k≥9` is a different, outer-profile/contact-selection premise and is not re-proved here.

The exact crossing enclosure from B152/G289 is `τ17∈(.546534,.546537)`. At the upper endpoint `R17<4.124722434772`, and monotonicity of `r−16/r` gives the printed upper pressure. Each endpoint crossing sign and radius-CDF bracket is rechecked by `independent-chi.py` using **direct integrated Taylor polynomials**, independently of G289's two-step recurrence.

B152's elaborate dimension-62 theorem is unnecessary for this argument: only its scalar 17/18 enclosure is used. After an all-rank `b≤1/4` exclusion, the simpler Appendix B.1 proof already gives `n≤62`.

## 5. The 32-pair refinement

For `k=9,10,11,12`, the lower chord pressures strictly exceed `.33492,.31766,.30281,.28985`, respectively. Since the actual pressure is strictly inside the chord, Appendix B.1 gives

`n<4/b0²−1`,

hence `n≤34,38,42,46`. The endpoint CDF brackets, density-crossing signs and pressure inequalities have all been independently rechecked. The direct Taylor calculation uses degrees 79 and 80; the archived manuscript table check uses degrees 99 and 100 and the tighter `m0±2·10^−14` brackets. Both approaches pass.

The counts are `sum_{k=9}^{16}(48−k)=284` and `(48−34)+(48−38)+(48−42)+(48−46)=32`; the residual count is 252. This arithmetic is correct **if** 48 is first established for each actual contact. The 32 exclusions themselves remain valid even without that global cap; only the stated finite list uses it.

## 6. Replays and publication recommendation

Owned replay directory: `../replays/cap/` relative to this report. All copied originals are preserved unchanged. Independent scripts: `independent-cap.py`, `independent-chi.py`; exact outputs in their `.json` files, readable outcomes in `.log` files. Archived scripts replayed: `R186.py`, `R188.py`, `R189.py`, `G289.py`, `B152-ties.py`, `B152-rank.py`, `check-tables.py`. The B152 tangent script initially needed the absent SymPy package; after installing SymPy in `the Python environment`, the unchanged script passed. The tangent Bernstein minimum is `0.004681212311476146` (maximum subdivision depth 2), and all six operator endpoint checks passed. Both the initial environment-error log and the successful `B152-tangent-sympy.log` are retained.

For publication, retain Appendix B.1 and the elementary four refinements. Present the cap-48 argument only with an explicit analytic dependency ledger and its complete versioned supplement. Until those inputs have an end-to-end reading, the honest conclusion of this audit is: **the dimension-48 terminal algebra is independently validated; the complete dimension-48 geometric theorem remains under review**. No additional equality classification follows.

The companion TeX module compiled twice to four pages with no overfull/underfull box or unresolved-reference warnings. The PDF is `cap.pdf` beside the source; rendered pages are preserved in `replays/cap/page-*.png`.
