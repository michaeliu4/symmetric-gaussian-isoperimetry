# k16 high-angle and far-radius spatial audit

**Assignment:** R294's high-angle column x>=.50 and its all-angle spatial
far side B199/B197/B194/B193/B190, including pressure-uplift companions.
Source commit: `base-edition`.
Owned artifacts: `replays/earlyhigh/far/`.

**Final verdict: conditional pass, with the two required dual-certificate
corrections below.** All assigned high-angle and far-radius spatial
checks are complete. B197/B199, B193/B194 including their width bounds,
B190, and the far plateau companion pass. The two near-tail uplift
companions passed independently under full_cap. The formerly unavailable
B197 carrier argument is reconstructed and checked here. Full_cap has
also completed R292K and the remaining R293 projection rows, closing the
previously pending finite input to the middle high-angle cell.

No local numerical control remains deferred in this assignment, and no
unrepaired local mathematical gap was found. This is conditional on the
explicit shared analytical and global reduction inputs listed below; it
is not independent acceptance of the full theorem. No accepted claim was
changed. All owned replay jobs have finished.

## Exact scope and ownership

This concerns the actual positive T133 maximizing **16/17** contact and
one fixed physical T175/T189/T207 trial. R294 applies it at effective
n=28–48, actual tangent d=n−1=27–47. It is not an off-contact inequality,
a derivative verification, or a prescribed-ambient profile theorem.

Here s=|A|, x=sum alpha_i³, z=a sum alpha_i, sum alpha_i²=1,
a=1/E(support), B=ab and .25083<b<.25342. In the finite scripts t=s;
in B190/uplift-40, t=s^(-1/2). Neither is the single curvature slot called
t in derivative certificates.

| Region | Spatial source | Audit ownership |
|---|---|---|
| .50<=x<=1, 0<s<=2.4, z<=.65 | B199 | this audit |
| .50<=x<=.74, 0<s<=2.4, z>=.65 | R290–292 | tie16 replayed R292; full_cap owns carriers/projections |
| .74<=x<=1, 0<s<=2.4, all support | B197 | this audit |
| 2.4<=s<=2.5, every angle/support | B194 | this audit; stronger uplift-24 already passed by full_cap |
| 2.5<=s<=4, every angle/support | B193 | this audit; stronger uplift-25 already passed by full_cap |
| s>=4, every angle/support | B190 | this audit, transferred from tie16 |
| x>=.80, s>=4, pressure plateau | B197-uplift-40 | this audit, transferred from tie16 |

Endpoints overlap. The high-angle cells split support at .25,.45,.58,.65
and, for B197, .694. Their radial cuts are
0,.70,.881,.940,1,1.015,1.18,1.40,1.55,1.60,1.80,2.10,2.35,2.40.
The outer shoulder additionally splits at 2.50,2.65,2.85,4. The infinite
tail is the entire 0<t<=.5, split at .25; no finite s cutoff replaces it.

## Necessary certificate correction

Let J=28(1+s)−(1/15)/.00288 and d_x=x−chi. R194b's longitudinal price is
s²(1+s)d_x²/J. Both original `B197-dual.py` and `B199-dual.py` used only
s²d_x² after clearing J, omitting **(1+s)**. Thus their archived successful
outputs alone do not establish the required price comparison.

The two corrected copies replace `(q(.19)*J-t*t)*D` by
`(q(.19)*J-t*t*(1+t))*D`. All 28 rational Bernstein tests in **each** file
remain strictly positive, without subdivision or a changed field/budget.
The least controls are >.172821033219753 and >.0842357810873007.
Use these corrected copies in the assembled evidence. See
`replays/earlyhigh/far/REPAIRS.md` for the derivation and saved paths.

## Carrier reconstruction and support geometry

`R251.md` is unavailable at the source commit; `R251-contraction.md` is an
unrelated low-pressure argument. The actual B197/B199 carrier uses R177's
four polynomial pairs. Their data are identical in the three consuming
programs, and their values and first s derivatives join exactly at s=1.

The eight B197-carrier residual aggregates pass, minimum
.038465983473444945. On decoding its rescaled pressure beta=b/.065, the
verified lower barrier is precisely

Ptilde_j = P_j + (2/9)b²/(1+s²) − .15b².

It is a subsolution for the general R177 normal ODE with
|gamma/b−1|<.005325. The corrected zero anchor and infinity bound satisfy
the maximum-principle hypotheses. This proves the .0043 left and .0106
right carrier debits actually used by the spatial programs. The proof is
written out in REPAIRS.md, including an independent kernel integration
identity and the nonvanishing moving-cutoff cancellation at node j=1; an unexplained unavailable reference is no
longer being assumed. `interfaces.py` separately checks the zero anchor,
normalizations, joins and debit sizes.

T137 is used for its **primal product** chord for both normal signs,
including after a focal cutoff. The conjugate chord is not composed with
the integrated width. These j-values are virtual equal-curvature product nodes, not the
effective core dimension n. B199 tests every one of nodes 1–4; B197 needs only
nodes 1–2 since x>=.74>1/sqrt(2). After multiplying by positive
(1+s)^8 on the right chart, the scalar endpoints use the actual Bernstein
polynomials, not a fitted floating integral.

The support caps have also been checked independently of the spatial
score. `B197-caps-only.py` passes all 20 boxes / 40 signs, with least
squared margin .004210839954113164. Subject to R195/R184's moment aperture,
this gives x<=.607+1.24(.80−z) for the relevant high-support branch.
Monotonicity excludes z>.752 if x>=.74, and then gives z<.694. Therefore
**z>=.65 implies x<=.793<.80**; x<.74 is automatic. The argument is valid
for 16<=d<=47 (effective n=17–48), not merely n>=28. It supplies the
inactivity of T202 requested by tie14 and full_cap. The actual a-range is
inside [.125,.25] by a>=b/2 and a/b<.98614; the affine R184 tiers are used
on their valid sides, not extrapolated as stronger bounds.

## Geometry-to-scalar checks

- Both R194a options are paid pointwise. Their integrated choice remains
  global. B199 uses .04675G exactly once, giving native supremum
  `(M−z²)/31.46 * (1−sqrt(.04675 A))_+²`, and .16675=.120+.04675 for the
  bounded angular supremum. B197 and the far rows are stronger and need
  no extra Gauss credit. No unused reserve is transferred to other cells.
- The true reset is (1+s)(s−S_x)². S_x is in [.88,1]. Choosing 1 below
  s=.94 and .88 above it bounds the entire square from above; it does not
  replace x by the longitudinal anchor chi. Every script's reset debit
  has this direction.
- Raising support below .25 is legitimate: the centered-square argument
  stays positive and is decreased by replacing z by .25; the adverse
  product (theta−z)(xz−a) increases up to .25. For mixed far supports,
  actual z is at least Z−.03 and at most Z. Pure low supports drop the
  nonnegative means; their displacement vanishes. The five far support
  slices cover clipped-low, mixed and pure cases separately.
- The low-arm pressure envelope follows by solving T168's linear ODE:
  sP0=j s²+C s^.18−I s^(−1.4), with slope-jump terms at 1.015 and 1.18.
  Right-chart tangents and height secants have the required concavity
  directions. The high arm freezes at 2.65. The blend subtraction is
  bounded using 0<=r<=1; on the high-angle support cap its coefficient
  lies between .19 and .20. The sign-uncertain .881–1 interval pays the
  explicit offset/blend difference rather than choosing a favorable
  sign of delta.
- In B197/B199 and the outer-tail rows, the local clip is 2.10 below
  1.40, 1 on 1.40–4, and .80 above 4. R292 has its separate 1.95 switch.
  The corresponding .08 or .16 debit dominates the **one** .072 global
  clipping norm. For clip 1, x^(−1/3)>=(4−x)/3 and s>4/3 justify the bound
  even when no curvature crosses the clip. No clip is differentiated.
  The global regression/modified-height proof and exact S98zzu replay
  are supplied by full_cap's `reports/large16.md`, conditional on its
  stated matrix/moment aperture.
- T202 adds at most .000245 min(s,2.65)² to P on x>=.80. Its loss is
  .000245 min(s,2.65)² s(delta)_+. The .881 cutoff makes delta<=0 below
  it, so no debit is needed there. Above 2.65 the addition remains as a
  constant plateau; all three uplift companions retain it. High support
  does not require this correction because x<=.793 there.
- The far half-normal bound is verified from positive moment series,
  with an explicit remainder: 2(.697)+.445 integral exp(−u²/2+.065u) du<2.
  For finite-shoulder widths, positive-weight product monotonicity permits
  evaluating at s=2.4 or 2.5. Below x=.50, the real-angle Jensen bound
  follows from concavity of log(psi(tu))/u²; its x derivative has the sign
  of t. Above .50, the four-node primal chord applies. The degree-300
  Taylor remainder is <10^−100 on the inward positive-exponent portion,
  and every discarded infinite tail is <10^−5. These analytic remainder
  bounds are separately checked by exact fractions in `interfaces.py`.

## Shared prerequisites and independently owned controls

The following are dependencies, not consequences of these local signs:

1. T133's positive-contact reduction, smooth compact convex essential
   core, ordinary stability, and effective-dimension cutoff. No equality
   classification or prescribed-ambient conclusion is proved here.
2. The R184/R195 moment ceilings and their full upstream variational
   chain; V174's actual chord bounds; and B189's common global mean
   m=Ef<=.515. The arithmetic interfaces to their supplied bounds are
   verified here. tie16 reports B189's mean replay passed.
3. The full derivative ledger (T207 and its singleton/distinct companions).
   This audit verifies its scalar side and field compatibility only.
4. The global R194a selector and S98zzu matrix aperture. full_cap supplies
   the one-regression/height proof and S98zzu polynomial replay; its
   remaining S98zzt matrix/moment aperture must retain the exact stated
   verification status.
5. The middle high-angle cell .50<=x<=.74,z>=.65 is covered by the other
   readers: tie16's R292 spatial replay passes, and full_cap completed
   R290, R291, R293 base/b/c/d and R292K. In particular R292K passes all
   32 rows, minimum 2128×10^−7; R293c's eight narrow rows pass after the
   stated intercept corrections, minimum 973×10^−7; R293d's four wide
   rows pass with minimum 2601×10^−7. Full_cap independently checked
   the carrier/projection derivation and final window/intercept
   consumption. These are inherited independent verifications, not
   replays performed by this audit. Their outputs are in
   `replays/cap/large/` and the synthesis is `reports/large16.md`.
   There is no remaining deferred finite control in this interface.

Uplift-24/25 were not duplicated: full_cap's checked scripts are byte
identical to the frozen sources (SHA-256
954bf1f9a61923cb43ac710171416fac67cb7f89bf2455a64917d7515cf50a29 and
68cb77a3cb12271034ea907f68233d394615b95a3101a24039c27b96541eb0d6).
Their minima are >.002218599571287 and >.10881. This explicitly distinguishes
checks performed here, inherited independently checked controls, and
shared analytical/global premises. No local finite replay is still pending.


## Final observed replay results

All minima below are lower bounds in their respective cleared
normalizations; they should not be compared as geometric margins.

| Program / package | Observed result |
|---|---|
| B197.py | PASS, all 13 radial intervals; left minimum .07147924169144579, right minimum 2.0009533379296367 |
| B199-low50.py | PASS, all 13 radial intervals and four product nodes; left minimum .05890595126501281, right minimum 25.47300126235331 |
| B197-dual-corrected.py | PASS, 28 signs; minimum .1728210332197531 |
| B199-dual-corrected.py | PASS, 28 signs; minimum .08423578108730079 |
| B197-carrier.py | All eight exact residual aggregates positive; minimum .038465983473444945 |
| B197-caps-only.py | PASS, 20 support/a boxes and 40 signs; least squared margin .004210839954113164 |
| B193-shoulder-flint.py | PASS, spatial minimum .13134502517848157; low-angle width upper 2.214679005828854, four-node upper 2.1260178358836272 |
| B194-shoulder-flint.py | PASS, spatial minimum .02040479041928705; low-angle width upper 2.2893489520943957, four-node upper 2.1869714454363147 |
| B190-tail.py | PASS, 32 tensor boxes; all controls nonnegative, controls with t-index>=2 strictly positive, minimum 2.5060300368139223×10^−5 |
| B197-uplift-40.py | PASS, 20 tensor boxes; same endpoint convention, minimum 2.267069967369478×10^−5 |
| B197-uplift-24/25 | Independently passed by full_cap; byte identities and consumer modifications checked here |
| interfaces.py | PASS, 88 exact rational comparisons plus exact nodal-array/C1 equalities |
| carrier-identity.py | PASS, three exact symbolic nodal-ODE/correction identities |

In the infinite tail the zero controls at t=0 are permitted: that point
means s=infinity and is excluded from the actual boundary. Positive
controls with t-index>=2 force strict positivity at every t>0, including
the two radial joins. No unsupported strictness at t=0 was inferred.

`FINAL-CHECKS.json` and `logs/summary.json` retain the parsed final outputs
and execution history. `check_outputs.py` explicitly checks the carrier
script's printed minima, which that original program did not assert.
The original dual success logs remain historical and must be consumed
only together with the corrected dual files.

The finite-shoulder accelerated copies retain exact rational arithmetic
(SymPy 1.14.0 / python-flint 0.9.0, Python 3.12.7, assertions enabled).
B193's retained completed original output prefix matches the accelerated
run byte-for-byte; its interrupted partial log is not counted as a full
pass. B194's Taylor expansion is an exact rearrangement of the same
polynomial, documented in REPAIRS.md. No approximate acceptance threshold
or numerical quadrature was substituted. All changes stay in this
owned report/replay folder, with original evidence preserved.
