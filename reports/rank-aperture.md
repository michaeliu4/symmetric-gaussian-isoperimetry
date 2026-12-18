# R195 rank aperture and outgoing large-rank interfaces

17 December 2026. Narrow follow-up to `final-interface.md`. Reviewed the actual `R195-CODAZZI-WEAK-AXIS-RANK-APERTURE.md`, `R195.py`, the current R184/R184a, R185 Case II, R192, R193, R292 §1, and T203–204 geometric interfaces. Only this report and `replays/rank-aperture/` were written. No long derivative jobs were repeated.

## Verdict

**The R195 rank aperture passes this review and fresh exact replay, under its stated upstream actual-contact, ordinary-stability and moment inputs. Its use to narrow R294 to `.14<a<=.22039` for effective dimensions `28<=n<=48` is valid and acyclic.** There is a shorter proof of the upper cutoff in this actual range:

\[
 d=n-1\ge27,\qquad da^2<1.302,\qquad
 27(.22039)^2-1.302=.0094373067>0.
\]

Thus `a<.22039` follows directly from R195. The longer R292 staircase is needed only to include effective dimension 27 (`d=26`); it is valid too, but unnecessary for the narrowed R294 derivative runs. No R294 spatial or derivative estimate is used to obtain this aperture.

The only false printed inequality found in the outgoing interface is the already reported T204 statement `p_*(.925)<.729`. The correct bound is `<.72901<.73`. Its actual checker seeds use `.73`, and all required geometric caps retain positive margins. No checker domain or field correction is needed for this rounding repair.

## Incoming scope and algebra

R195 uses an actual positive maximizing 16/17 contact, with `16<=d<=47`, `.25<b<.25342<.254`, `a=1/E u=by`, and `y>=1/2`. Its incoming dependency order is:

1. Corrected ordinary trace and inverse entry, R184/R184a, and R185 Case II provide `da^2<1.318`, the trace/covariance floors, and the reference-weighted exterior clocks.
2. R192 gives `T<.88 D_*`, where `D_*=da^2-1+ab`, and the centered angular inequalities with the retained negative radial terms.
3. Current R193 gives `L/T<.870`. It uses R184–185 and R192, not R195. Its corrected inverse tangent is the one in current `R193.md`, with the symmetric-part floor for `N M^{-1}` where `M=E A`.
4. R195 combines these to improve the rank roof. Neither the high-dimensional calibration nor any of its derivative signs occurs in this chain.

The dimension ceiling `d<=47` is from the separate actual-core pressure cap. R195 does not replace it with an ambient witness bound. The pressure `.254` used in its exact test is an outward enlargement of the actual chord, not a claim that the physical contact reaches that endpoint.

For each R195 row, `L<.87*.88(.318+B_+)=L_m` and `X=B+Lambda<X_m` follow from the incoming inequalities on the same core. The R164 matrix floor is weakened in the correct direction: the rational function `(1+.213b^2)/(2+(y_++L_m)b^2)` decreases in `b` on these rows, so evaluating it at `.254` is a lower bound. The exact replay asserts the needed `g`, `X_m`, positive-square and denominator bounds.

The enlargement of the first row to `y=.64` remains within the R185 clock rectangle: `a>=.25*.64=.160>.143`, `a<=.254*.84<.229`, reference curvature is within its stated box, and `E_0=.98614-y<.35`. The quadratic upper comparison is increasing in the actual normalized displacement over this interval, so replacing it by `E_0` has the stated sign.

I rederived R195's cancellation explicitly. Add `lambda` times the valid inequality for `T` to both sides of the starting variance bound, in the sense

`d_J V + lambda T <= old right side + lambda [alpha V_A + z/(4alpha) + (v+B_+)L + p^2 j/(4v)]`.

After the `j` bound is substituted, the definitions give exactly

\[
 U_0+1.915J_1=\lambda,\qquad
 2U_0+\lambda/(4\alpha)=3.2J_1.
\]

Hence both `T` and `z` cancel, without discarding an adverse term. The negative radial-square coefficient is `X_c>0`; completing in its one `sqrt(r)` leaves the displayed `P_L`. The negative `L` terms use `B_-`, while the adverse mixed radial terms use `B_+`, as required. The common `H` square is paid once against `d_J P>=1.23 I`.

The weak-axis tilt is a single constant matrix chosen from the eigenvalues of the global symmetric normal predictor. It is not a pointwise selector. Its off-diagonal costs are inherited from the R185 Case II bounds `||N||<.356`, `||E A^2||<.283`; the R195 choices `t_0<=.87`, `g>.488` do not enlarge their adverse ranges. The scalar tests verify the two convex chords and the quartic weak-axis cost. Monotonicity/convexity of the axis function then covers every admissible axis, not just the chord endpoints.

The contradiction requires the coefficient of hypothetical `da^2` on the right to be below one. This was checked separately for all eight rows by exact rational arithmetic; it is `G_0 b^2 lambda alpha/d_J<1`, not merely positivity of a final sampled residual.

## Fresh replay and exact coverage

The correct companion is `src/R195.py`. `src/R195-replay.py` concerns an older, unrelated angular-transfer calculation and supplies no evidence for this result. The former was read, copied byte-for-byte to the owned directory, and run once with one CPU thread. It completed with exit zero and no stderr. Its decisions use SymPy rationals, Python object integers and exact tensor Bernstein coefficients; floats are used only when printing results. Directed radical upper bounds use integer square roots at scale `10^8`.

The eight closed strips cover `.64<=y<=.84`, with minima across the rows:

| Check | Fresh lower margin |
|---|---:|
| First convex chord | `.0010686639694886511` |
| Second convex chord | `.0006764539263308519` |
| Weak-axis quartic | `.00013192216300665014` |
| Final rank contradiction | `.0003896582309807924` |

The code verifies polynomial degrees before taking its degree `(8,8)` tensor bounds and degree-16 univariate bounds. It checks both endpoints of `1/omega` and `L`; the expressions are separately affine in those variables, including their product. All cleared denominators and outward square-root directions used here are positive. There is no interpolation over geometric configurations.

Below `.64`, corrected S80 gives `da^2<=2y<1.28<1.284`. Above `.84`, the descending R184 tiers give at most `1.291`. Thus the full range of admissible `y` is covered, including the exact joins, and the global conclusion is `da^2<1.302`.

## Lower and upper `a` cutoffs

The lower bound is direct and does not use R195:

\[
 1\le da^2+ab\le47a^2+.25342a.
\]

At `a=.14` the right side is `.9566788<1`, and it increases for positive `a`. Hence `a>.14`. Independently, the angular coordinate satisfies `x=tr(alpha^3)>=1/sqrt(d)>=1/sqrt(47)>.14`. These are two different uses of `.14`; neither substitutes angular `x` for reciprocal mean support `a`.

For completeness, all R292 staircase arithmetic also passes independently. The inequalities `.201/.25342>.79`, `.205/.25342>.805` activate the appropriate R195 tiers. Then

\[
 29(.21124)^2>1.294,\quad
 28(.21429)^2>1.28571,\quad
 27(.21727)^2>1.27453,\quad
 26(.22039)^2>1.26284
\]

give successive integer dimension drops. For each of the last three rank roofs, the contradiction threshold `sqrt(M/d)` lies above `.84*.25342`, and squaring positive quantities proves

\[
 1.291-.95\bigl(\sqrt{M/d}/.25342-.84\bigr)<M.
\]

All later R184 affine pieces lie below that continued line. Hence the R292 conclusion is valid already for `n>=27`. On the actual `n>=28` R294 range use the shorter direct argument at the start of this report.

It follows that pruning only boxes whose **certified lower** `a` bound exceeds an enclosure of `.22039` cannot remove an actual R294 contact. This conclusion does not authorize the same pruning for all original `n>=17` derivative theorems.

## T203–204 outgoing range

T204's geometric seed reduction uses the full `16<=d<=47` aperture and R195's global `M=da^2<1.302`. Its additional relaxed affine roof

`M<=1.2155-1.885(y-.90)`

is a consequence of R184: compare affine endpoints on `.84..87`, `.87..90`, `.90...98614`, and use the global `1.302` below `.84`. The roof comparison has an exact equality at the `.90` endpoint of the preceding tier; non-strict dominance is sufficient because the actual geometric rank bound is strict. The source's support cap is therefore not derived solely from the coarser rectangle `M<=1.302,a<=.25`.

For `z>=.83`, the preliminary Cauchy bound excludes a slot `v>=.85`. Up to `a=.217` the relaxed support expression increases in `a`; above it the affine roof makes that expression decrease. This proves the T203 cap with `A=.217,M_0=1.302`. The same unit-spike bound applies to T204's nonnegative cubature. Its low-node weight is greater than one (in fact greater than 2.58 on the mixed seeds), so the central cubic residual bound also applies; it is not being asserted for unrestricted arbitrarily tiny cubature weights.

Independent rational radical enclosures give

`p_*(.925)=.729004588234745...`, and `p_*(.96)<.691`.

Thus replace the printed `.729` by `.72901` or `.73`. The resulting angular bounds `x<.510` on both supports and `x<.452` on pure support, `z<1.142`, pure hinge bound `.099`, derivative bound `.88`, and `-p_*'(.96)<1.2` all pass fresh exact/enclosed checks. The mixed hinge increment remains paid by its support reserve. Therefore the high-angle repair is absent on this patch as claimed.

The seed restrictions also pass:

- Pure support: `R>.103`, the stated positive off-slot square mass, and `h<.28`.
- Mixed support: `p>=.2171>45(.069)^2`, `h<.29`, and `R>=.34`. The latter follows from the exact factorization `.04+.34t^2-t^3=(.5-t)(t^2+.16t+.08)>=0` on `0<=t<=.5`.
- The pure cap `.712` is a safe enlargement of `.691`. The mixed cap `.73` includes the corrected true endpoint. Both signs and joins at `.925`, `.96`, `.94`, and `1.14` retain their intended closed domains.

T204 remains a local derivative result on `.94<=s<=1.14`; the aperture proof does not extend its radial scope or prove its derivative signs. Those 26 accepted invocations were already reconciled in `large16-deriv.md` and the seams in `16-joins.md`; no long run was duplicated here.

## Evidence and audit boundary

Owned evidence: `R195-original.py`, `R195-replay.out`, empty `R195-replay.err`, `provenance.json`, `independent_checks.py`, `independent-checks.out`, and `independent-results.json` under `replays/rank-aperture/`. The independent helper proves 51 rational/enclosed scalar signs and three exact cancellation/factorization identities. Its first version incorrectly demanded *strict* separation between two auxiliary roofs at the exact `.90` join; the correct requirement is non-strict dominance. That first script is retained as `independent-checks-first.py`. No source inequality failed there.

The present review closes R195's fresh sign replay, its algebraic transfer from the stated incoming bounds, and its `.14/.22039` and T204 outgoing scope. It does not re-certify the entire earlier moment bootstrap, general Gaussian regularity, or all R294 derivative/spatial programs. Those remain the independently audited prerequisites named above.
