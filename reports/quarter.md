# Quarter-pressure independent audit

Date: 2026-12-17. Source commit: `base-edition`.
Audited the optional `CONTACT-PRESSURE-025-ASSEMBLY.md` route, not the separate
B180 baseline. Files in `src/` were read without edits. Own computations and
retrieved originals are in `../replays/quarter/`.

## Verdict and concrete correction

The terminal exclusion survives the checks made here, **conditional on the
entry and shared analytic premises listed below**. I found a missing active
reference and supplied a short replacement. This is not an independently
completed end-to-end verification of every ancestor of the route, and must
not be promoted to that status from the passing scripts.

`R272-combination.md`, final sentence, invokes `T269a` for `t<.63`.
`T269a.md` is absent from the local sources and a direct fetch at the pinned
commit returns a missing-file error. `R278-one-line.md` repeats this reference. It is
an active dependency because T270 row 3 requires this bound. It can be
removed as follows, using the actual T269 rather than an invented original.

After R272's preceding estimates we have `gamma<.61`, `lambda<.31`,
`D<.24`, and `E sqrt(q)>.94`. Suppose `t>=.63`; then `lambda/t<.5`.
Use the improved pointwise estimate of T269 §1, with `eta=.041`, and its
§2 scalar payment at

```
rho=.5, A=.066, L=.156.
```

In that payment the coefficient of Z² is negative. Using the rational
upper bounds `sqrt(.5)<.708`, `sqrt(.5/.9375)<.731`, its unrestricted
quadratic maximum plus the larger variance-endpoint cost is less than
`0.174187408315 < .175`. Therefore the **first** inequality of T262.1,
as extended by T269, gives

```
t <= sqrt(2 lambda(1-lambda/gamma)) + .175 sqrt(lambda t)
  <= sqrt(.305) + .175 sqrt(.31 t).
```

At `t=.63` the right side is below
`.552269+.175(.441929)=.629606575`. The left minus right is strictly
increasing for `t>=.63`. This is a contradiction. Hence `t<.63`, exactly
the input required by T270. All new comparisons are verified with exact
rational arithmetic in `repair_exact.py`. The existing T269 pointwise
and variational derivation remains a premise; this repairs the missing
scalar continuation, rather than fabricating T269a's contents.

## Contact, ranks, dimensions, and endpoints

The route concerns **actual strict positive maximizing T133/T240 hazard
contacts**, with the exterior identity and ordering of T250 §1. It does
not establish a statement about every ordinarily stable stationary core.
It assumes a smooth compact strictly convex centrally symmetric essential
core, positive pressure, ordinary even volume-constrained stability, and
`D>0`. T250's exclusion of a sphere uses the exterior identity; it is
not permission to divide by D on an arbitrary round core.

Here `d` is tangent dimension, effective `n=d+1`, `k_model` is the
adjacent cylinder index, and `k` in G313b/G314 is **kappa**, not rank.
The pressure condition is closed `.22<=b<=.25`. R139 and the scalar
part of S98s give

```
1 < b sqrt(k_model) <= 1+.413/k_model.
```

Consequently the only possible model ranks in this pressure band are
`17,18,19,20,21`. The lower bound excludes ranks <=16; the upper bound
already excludes rank 22 at b=.22 and is decreasing in rank. Effective
`n>=k_model+1`. S28 gives tangent d<=83, S29/T270a puts d<=68,
S30 puts d<=46; all are dimension bounds on the actual contact, not
ambient padding. After the final `D<=.24,y>=.78`, the exact identity
`d=(1+D-y b²)/(y² b²)` even gives d<=40. Combining it with
`b²>1/k_model` gives these conservative final lists:

| k_model | effective n |
|---|---|
|17|18–34|
|18|19–36|
|19|20–38|
|20|21–40|
|21|22–41|

No finite rank list is used to justify the terminal polynomial test.
The bounds apply continuously to every admissible contact in the band.
At b=.25 the two displayed scalar rank bounds are already incompatible
for all these ranks; nevertheless the terminal formulas include b=.25.

The small region `D<=.0676,R<=.072` and complement
`D>=.0676 or R>=.072` cover with their shared boundaries included.
The bulk rows I (`D<=.12,R<=.10`) and II (`D>=.12 or R>=.10`) likewise
overlap. T271b is available on row I: its extra consequence
`kappa<=.731-1.627 lambda` follows from G312.4 with those bounds.
T272 establishes the reciprocal input G312.0 first; neither T271b nor
G312's angular conclusion is needed to prove that input. The small
region uses T271c, not T271's older, narrower thresholds.

The low-lambda replacement in amended G313b is legitimate:
`k_m(.16)>=.313>.312`, and the exact lower bound for the derivative of
`T/160` in lambda at fixed inserted k, after setting b=.25, is
`.07849093857122>.066` on `0<=sqrt(D)<=.26,0<=R<=.072`.
Thus it covers lambda below .16 rather than silently assuming it away.

The join at b=.22 is covered here conditional on entry; the separate
`CONTACT-PRESSURE-022` proof below that value belongs to the other audit.
There is no use of continuity to fill an omitted positive-D interval.

## Independent computations completed

The original G313b/G314 replay scripts were read before execution, copied
to the owned directory, and both ran successfully. They print exact
rational coefficient expansions but do not themselves assert all
downstream coefficient inequalities. The independent scripts below
therefore make explicit assertions against reconstructed formulas.

* `independent_exact.py` independently assembles amended G313b and G314
  from their displayed formulas using SymPy rational polynomial arithmetic.
  It imports no archived replay. All four small-corner faces pass. The
  certified displayed lower polynomials have minimum endpoint values
  `.101` and `.852`. All eight bulk faces pass, including their tails
  and the degree-eight positive-basis coefficients. The smallest normalized
  bulk coefficient is `.30357142857142855` for **1000 P**, not P.
  It also verifies negativity of the bulk completion coefficient and the
  asserted affine dependence on lambda.
* The same script reconstructs the three reflection-gradient scalar proofs
  in `R273-reflection`, `R275-tilted-reflection`, and `R275a-below`.
  All positive coefficient tests pass. Each squared remainder has exactly
  the ascending signs `-+++++-----`, the displayed interior positive
  endpoint, and the final positive endpoint, establishing the claimed
  two-root argument. In particular the often missing R<=.05 part of bulk
  row I has actually been checked here. Its J(.005) exceeds
  `6.17604e-7`, and its squared remainder at .005 and .12 exceeds
  `2.95554e-10` and `4.34857e-7`.
* `spectral_exact.py` reconstructs all five T268 spectral certificates
  from G293 §§1–3, R262-odd-gap and T266a. It checks both spectral
  quadratic minima, the constant face, six angular corners, and all
  21 coefficient quadratics on the moving face. All pass exactly. The
  minimum moving-face margins, multiplied by 10^6, in d-ceiling order
  87,68,46,33,30 are approximately `1.69817,16.06198,41.21622,.816218,37.24486`.
  Thus T268's `.34,.40,.49,.59,.60` gaps have a replay independent of
  the earlier pressure-certificate scripts. They refer to the
  `(d+2)`-nd odd eigenvalue, i.e. `(n+1)`-st, and still use T213 to turn
  the spectral gap into the regression inequality.
* `entry_sanity.py` independently reconstructs all eight S29 rows using
  the **unrounded** radical expressions of S23 within each row and the
  displayed preceding-row inputs. Every gamma, t, lambda, kappa, exterior
  multiplier and D rounding goes in the stated direction. This is an
  80-digit numerical sanity check, **not an interval certificate**.
* `repair_exact.py` proves the missing-T269a replacement above exactly.
* `v283_exact.py` reconstructs the bivariate rational coefficient proof
  in V283 §3 (the alternative unprojected lower support feeding S33),
  with closed-face limits included. See the output log for its completion.

## Analytic interfaces checked and remaining limits

I read the actual arguments behind the active quarter chain, rather than
accepting the final assembly's four-lane review assertions. Important
interfaces are consistent under their stated hypotheses:

1. G311 differentiates the same projected normal square before using it
   in the shear. The formula `grad f=2 A Pi(Sym G)nu`, the skew trace
   identities using symmetric GN and GM, the tangent-block projection,
   and the Young payment use one residual. Its derivative removal is
   not a second independent gain. The parameters theta=1.82, mu=.38,
   xi=.61 are valid through rho=.330 in the amended small corner.
2. G313b uses T271c for both H=(Sym G)² and H=GᵀG in separate necessary
   estimates. The reciprocal and skew terms are charged together as
   amended. The smaller-pressure numerical theorem V272.1 is **not**
   imported at b=.25: only its pressure-independent normal fourth moment,
   trace identities and expansion are reused with new constants.
3. G314's lower side uses the maximum of V281/V283 and V282 alternatives,
   through S33. It does not add their gains. The angular subtraction
   needs R359's unshifted odd form; T268 supplies a different positive
   gap for regression. These two inputs must not be conflated.
4. R275a is required below R=.05 in the upper-price row I; R275 by itself
   does not cover the whole row. Both exact scalar checks are retained.
5. V271's displayed original numerical scope D<=.35 does not by itself
   cover R271's initial D<=.50. R271 §2 explicitly extends its elementary
   trace calculation to J<=1.50; the requisite quadratic coefficient
   remains negative and its comparison uses `1.68<3/1.50`.

This audit does **not** establish all global prerequisites. In particular,
the actual-contact construction/regularity and rank orientation are
shared premises; the R27/T213/T244/T246 variational identities, T134's
exterior identities and scalar Gaussian estimates, V93/V180's .62
angular estimate, and the T249/T263/T270 integral majorants have not all
received a complete independent derivation plus replay here. I read
T270's signed-covariance argument and checked its aperture matching, but
did not independently interval-enclose every damping integral used in
§2. Likewise I read the V281/V282 moment/projection derivations and S33
support transfer, without separately replaying every decimal inequality
inside them. S28/S29/R271/R272's entire continuous entry calculation is
not replaced by the terminal sign tests or the S29 high-precision check.

Accordingly: **no remaining counterexample or failed terminal sign was
found; one active missing reference has a concrete exact repair; the full
short quarter-pressure route remains conditional on those analytic entry
and shared-foundation checks.** The computations alone do not prove
the all-shape Gaussian theorem or any equality classification.

## Missing/recovered files and provenance

The centrally retrieved T271b, V272, V276, V281, V282, V283 and R359 were
available and read during this audit. R262 in T268's citations means
`R262-odd-gap.md`, not an absent generic `R262.md`.

The following originals were fetched directly from the pinned
commit and saved unchanged in the owned replay directory:

| file | Git blob SHA |
|---|---|
|T266a.md|8170907540e8d3f988eec1c00c6e34f04f182b33|
|V271.md|98b56fce7f771541ef9fb588bb636bb9a56ce74a|
|V274a.md|fc67225f4c4d4dbbdd501e73fecadb60646f879f|
|T263b.md|cc99e50d591f8d1a60e5a0b9975e28aecb430ac6|

`T269a.md` remains genuinely missing at that commit (404), with its
needed implication repaired above. No other original is represented
as recovered by inference.
