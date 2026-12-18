# R194 to R194a: selector interface audit

2026-12-17. Independent check of the coordinate reduction, one-sided
bounds and source-to-program interface in
`src/R194a-K16-GLOBAL-INTEGRATED-SELECTOR.md` and `src/R194a.cpp`.
Ownership is limited to this report and `replays/calibration/`.

**Verdict: the interface closes.** I found no omitted admissible range
or wrong-direction bound between the stated R194 hypotheses and the
scalar inequalities actually checked by R194a.cpp. In particular the
cutoffs `p<.745`, `X>.003` and `f>.50` follow with strict room; they are
not empirical truncations. The corrected sixth p strip is present.
No executable, theorem constant or domain needs repair.

This checks the part a successful finite replay cannot establish by
itself. The original R194a program and the tie16 replay copy are byte
identical. I inspected the complete existing six-row transcript and did
not repeat its 88,258 visits. New exact checks cover 32 interface gates
and the key symbolic transformations; their sources and outputs are
under `replays/calibration/`.

## 1. Initial domain: all six coordinates and both end strips

Here f is the **global inverse-moment ratio**, not the physical trial
function or its mean. With `X=Tf`, `p=ell/f`, `W=n1/f`,
`xi=W-.477 s1/f`, and `r=sqrt(1-k_ang/T)`, the transformation is valid
because T>0 and f>0. The relevant R194 range is effective n=18–48;
n=17 is handled separately. Thus the range n=28–48 in the final
large-dimensional argument is included.

R192's geometric dichotomy gives `T>.006325` when n≥18. R193 gives
`ell<.870`; its first-price proof already handles `ell≤.390`, so only
`ell>.390` enters R194a. R194's inverse lower bound gives

`r_minus=min(.386 ell,.3993 ell-.0101) > .373 ell`,

since `(.3993-.373)(.390)-.0101=.000157>0`. The moment aperture gives
`eta=(1-b² y)²(1+.465b²)²>.929`; the check retains y≤.98614 when
proving this, rather than replacing b²y by the coarser b².
Consequently

`f > (1+.373*.929) ell = 1.346517 ell > .52514163`,

`p < 1/1.346517 < .745`,

`X > .006325*.52514163 > .003`.

At the other end, `f≤h_plus=1/(1-.73b)<1.228<1.229`. Hence
`p>.390/1.228>.317`. The upper X bound requires the stronger R192
estimate, not merely the displayed T<.353:

`T < .88(da²-1+B) < .88(.318+.0643)`,
`X < .88(.318+.0643)*1.228 < .414`.

Finally R194.2 implies
`0≤xi≤W(1-.477 b/.445)<1.228(1-.477*.25083/.445)<.92`.
The remaining intervals `.50≤y≤.98614` and `0≤r≤1` are the stated
moment and angular-energy bounds. The slightly enlarged program
constants `.2508≤b≤.2535`, `.0629≤b²≤.0643` contain the actual contact.

The source loops over all six adjacent closed p strips with endpoints

`.317, .38, .50, .62, .70, .73, .745`.

The final index −1 is the lower strip [.317,.38], correcting the
historical omission. The upper strip [.73,.745] is also present.
Boundary points are included in both adjacent closed boxes; no missing
seam is inferred from strict inequalities. The stored transcript has
indices `4,3,2,1,0,-1`, 88,258 visits and 44,132 terminal rectangles.
For every row, `visits=2*(discard+first+second)-1`, and each second-price
margin exceeds the programmed 10^-6 threshold.

## 2. Tightening and feasibility discards are one-sided

For an endpoint rectangle `[t,x]×[j,p]×[k,f]×[h,y]×[i,c]×[r_low,r]`:

* `k←max(k,.39/p,t/.353)` follows from ell>.39 and T<.353.
  `f←min(f,.870/j)` follows from ell<.870.
* `y←min(y,.98614-tj/1.723)` follows from R184's ceiling with
  `L=ell T=p_true X_true≥jt`. Its use in every later quantity is valid.
* The D tiers 1.318, 1.314 for h≥.785 and 1.304 for h≥.805 are exactly
  the already audited R185 tiers. Since
  `da²=q0+VT+Lambda>q0+T/.88`, rejecting
  `q+t/(.88 f)>D` removes only infeasible boxes.
* R276.4 is used at all five allowed tau values. Its y and T
  coefficients are positive and its yL coefficient is negative, so
  upper y,T and lower `hjt` give upper N. Taking the minimum with .356
  and the maximum with .14 is valid even when the true N is below .14.

The q and Q in the program are lower bounds for q0 and Eq, respectively;
both remain positive. The rank expressions bound `lambda d0` and
`lambda y² d0` from above, so `u=x z(1-j)/eta` bounds the one residual
trace. No second residual allowance is created by using it in several
necessary inequalities.

## 3. W, omega and V bounds

Substituting `sigma=(W-xi)/m` in R194.2 gives

`W-1 ≤ (M_plus b_plus xi+m lambda_plus W)/(1-N)
        +u(W-xi)/m`.

Collecting W gives exactly the source's denominator `1-N-A0`, where
`A0=m lambda_plus+(1-N)u/m`. The maximum of the affine xi term is taken
over **both** i and c; its coefficient need not be positive. The
denominator is positive even under the coarse global box bounds, as
verified independently. Taking the minimum with 1.228 is justified by
the h_plus bound above.

The Cauchy half of R194.2 gives

`omega(1-xi/W-m lambda)≥m lambda`.

Replacing xi by i and W by its upper bound enlarges the denominator
and weakens the resulting lower bound omega0. The `.001` floor can
only weaken it further. On a feasible box positivity already follows
from the lower bound on s1 in R194.2; the exact checks prove a margin
well beyond the stated .04.

All three expressions for v_v bound V/f from above. The first is
`(da²-q0)/X-lambda p`. The second is the h-secant of R194.1:
`p_minus=1/.486-lambda`, `h_minus-1<.0324` and the secant slope is
strictly greater than 8.7 throughout the pressure interval. The third
is the other resolvent chord in R194.1. Its numerator stays positive,
so replacing its positive denominator by the lower pressure endpoint
has the advertised direction. The necessary
`V>1/.88-lambda ell` supplies both the feasibility rejection and the
later improved W ceiling. Applying that ceiling after omega0 was
computed does not invalidate omega0: it remains a weaker valid lower
bound. Rejecting `W<1+omega0` is therefore safe.

## 4. First-price test and gamma reduction

The Young parameter .13 gives the stated `J≤J0-Jz gamma`. The quadratic
in r has strictly negative quadratic coefficient. The code's J0 is its
exact maximum over `rho≥r_low`; allowing rho>1 only enlarges that bound.
H0 uses the upper r endpoint. The two-vector inequality with lower
`o=(1-B ell_plus)²` and upper V and lambda*ell implies the displayed
discriminant and lower gamma root. A negative discriminant is
infeasible. Clipping a negative interval lower endpoint to zero before
taking a square root is safe for the feasible nonnegative radicand.

If the first integrated option fails, both the weighted and unweighted
Cauchy prices hold. Any convex combination of them, and every positive
Young beta, give the stated affine gamma inequality. The program
chooses beta from the six listed values, and clips zeta into [0,1].
Its zeta denominator is positive by the already enforced lower V
bound. The affine expression is checked at gamma_lower and .62.
Interval rounding does not assume exact cancellation: the residual
coefficient is still included explicitly. A successful first test
therefore contradicts failure of the **one global** first option.

## 5. Second-price normalization and signs

R277 is applied to **L transpose** under the Frobenius convention.
This matches R194's `tr(LA)` and preserves the displayed factor order;
it does not assume symmetry of L. Its scalar h, after multiplying by
`sqrt(s1/f)`, has the hcap ceiling in the code. Moreover
`Gamma/b≤b_plus X/eta`: use `Gamma=Lambda+R`, R194's upper R estimate
and eta≤1. The code's cmax bounds both a and c(N), while
`1/(Q-U0)≥1`; hence JH is a lower bound for R277's J0.

For fixed relaxed u, sigma and JH, the maximum of
`sqrt(h)+sqrt(u(sigma-JH h))` is attained at the lesser of hcap and
`sigma/[JH(1+JH u)]`. This is exactly `hsq`; its square is R_s.
Enlarging u and sigma, lowering JH and enlarging hcap all relax the
same optimization. In particular u is used once inside that residual
fit, not as two independent variance contributions.

For the remaining endpoint substitutions:

* `D_m` is an upper bound on the actual da² because
  `da²=q0+X(V/f+lambda p)`. The radial variance bound gives `Es>.92`
  uniformly. Thus `1-Es≤(1-Es²)/1.92`, proving the rational H_plus
  ceiling and the corresponding E_w and I_w bounds.
* For each chosen `e=h0 sqrt(t)`, `e²/X≤h0²`. The first s_U expression
  uses this and `r_minus>.36 ell`. Its bracket is positive on every
  feasible box, so division by the lower q0 is valid.
* `b2≤a² tr(M/b-mI)≤b3` follows from the D_m upper and
  `da²≥q+t/(.88f)` lower bounds and monotonicity of `y(1-lambda y)`.
  The three-term maximum X_f is a lower bound for the absolute
  seminorm difference in R194.3. Squaring it is therefore safe.
* The negative cross term in z_U uses the fact that
  `B(1-Bj)/(1-B)` is increasing in B. Its positive quadratic term uses
  lower a²,Q and upper X. Since z_U itself is nonnegative, taking the
  positive part preserves a lower bound.
* The subtracted normal square uses
  `|e q0-g0|≥(e q-x a_g)_+`; division by the upper x I_w keeps the
  subtraction conservative. The O debit coefficient is positive at
  both epsilon endpoints, so every pressure, y and `(1-p)/q0`
  relaxation in O_s has the required direction.

Dividing H1 and H2 by f and setting `z'=z/sqrt(f)` gives
`0≤z'≤sqrt(lambda p/2)`. The code evaluates both capped quadratic
vertices exactly. For H1 the expression
`D1²/6-1.5(D1/3-e z'_max)_+²` is the required maximum, including e=0.
The factor 1.408 bounds sqrt(1.98) from above.

After division of R194.4 by f, the two remaining gamma losses are

`2A sqrt(H1s(J0-Jz gamma)/f)+.120 gamma/f`.

They are nonnegative. Replacing f by its lower endpoint k therefore
weakens the sufficient inequality. Put `z=sqrt(J0-Jz gamma)` and
maximize the resulting concave quadratic over
`0≤z≤sqrt(J0-Jz gamma_lower)`. Exact completion gives precisely the
negative constant terms and **positive endpoint correction** in the
program. This is one maximization, not another use of the Jacobi
budget. The amplitude bound guarantees
`A b sqrt(T s_U)≤.040`; the .44 cap and six smaller factors only
restrict the available choices.

## 6. Dependencies and delivery boundary

The interface consumes the already audited positive-contact/moment
inputs in R192–194, the R185 rank tiers, R275's discounted lift, the
R276 normal ceiling, and R277's projected variance bound. Its first
price uses R193's weighted Cauchy implication with freely chosen
Young/convex parameters. The second uses only the single T169-1 row
of R194 §3, with net debit **−.120G** and reset endpoint **1/15**.
It needs no physical trial mean; B189/B204 are not premises here.

The result is the global disjunction

`E W0≥.2401 Lambda` OR
`E(W1+.006K+.003 D_x)≥.2401 Lambda`.

Each rectangle represents global moment values. Different parameter
choices or alternatives for different rectangles do not choose a
different option on subsets of the surface. This matches R194b and
the large-dimensional assembly. Neither the .012G nor the .03475G
payment may be used again after their sum has been charged globally.

New evidence: `check-selector-interface.py`, `selector-interface.json`,
`selector-interface.out`, `check-selector-algebra.py` and
`selector-algebra.out`. The 32 rational gates all pass; the symbolic
width collection, omega inequality, capped H1 identity and final
gamma-loss completion also pass. The report supplies the analytic
implications connecting these checks and the completed finite replay.
No remaining selector interface issue was found in this assigned scope.
