# k16 calibration and common global mean: independent check

2026-12-17. Scope: V174/V176 and B189/B204 for the actual positive
maximizing 16/17 contact, with the common field used for effective
dimensions 28–48. Owned files: this report and `replays/calibration/`.


## Verdict

**The assigned calibration and global-mean steps pass.** The exact V174
and V176 companions, initially absent from this audit checkout, were
recovered by the parent from the pinned source and replayed unchanged.
Their stated offset, tilt, height and derivative bounds hold. I checked
the accompanying continuous-parameter arguments and the signed
covariance/endpoint reductions behind B189/B204, not just the output
signs. B155's pressure-independent pointwise envelopes were replayed
here independently. The previous tie16 owner's exact Bernstein replays
for the three mean conclusions are complete and were inspected rather
than unnecessarily rerun.

No counterexample or remaining calibration gap was found. The invocation
must retain the **actual sharp pressure interval**
`.25083684 < b < .25341739`; V176 is not certified on every pressure in
the slightly wider `.25083 < b < .25342` bookkeeping interval. The current
`revision/supplement/large.tex`, equation `lg-sharp-pressure`, already
makes this distinction correctly.

This closes these named inputs, conditional on the separately audited
moment, contact and geometric foundations. It does not independently
prove all spatial/derivative sector signs, the selector disjunction or
the full dimension-free theorem.

## 1. V174: actual chord, bootstrap and stationary offsets

At a stationary radius, `R(R-b)=n`, the change of variable `r=t+R`
turns the unweighted tube into the chi density divided by its value
`rho_n` at R. Thus the two endpoint equations are exactly
`C+gamma(p_n-1/2)=rho_n`. Their difference gives
`gamma=Delta rho/Delta p`. Differentiating the chi tail and density yields
`rho_n'=b p_n'`; consequently the displayed ODEs for gamma and C have
the factor `gamma-b` and the stated signs.

`V174.py` uses integer outward intervals at scale 10^35. Its exponential
lower and upper truncations have degrees 127 and 128; the negative
argument gives the asserted remainder directions. The CDF series has
positive terms, and the asserted next-ratio bound below 1/4 pays the
remaining tail by one third of the last retained term. Square roots are
enclosed by integer square roots. There is no floating-point sign test.
I independently certified its two 35-place pi endpoints by Machin's
identity and 60-term alternating rational bounds.

The source code checks the anchor and the interval derivative constants;
its prose supplies the continuity argument. The added
`check-calibration.py` checks the numerical room in that bootstrap
explicitly: p, rho, Delta p and Delta rho stay strictly inside their
provisional intervals; integrating the positive/negative parts gives
the claimed gamma and C intervals. In particular the lower gamma
deviation is bounded by `.53(.001294)^2/2`, and the upper deviation by
`.53(.000130)^2/2`; the C bounds use `.32` in their place. The W enclosure
is closed because `.05 max|b-.252| < .0001`.

The identity `W_R=bW+m_n-R` follows directly by differentiating its
centered tail moment. V174's `calc` correctly implements this equation
in Taylor jets while **holding gamma fixed**. The actual chord lies
between the two checked gamma endpoints, and d and D are affine in
gamma. The difference of the two endpoint jets is taken before interval
evaluation, including the third-order remainder. Its asserted d-slope
is negative because the program subtracts in the reverse order from
the prose; the resulting inequalities agree.

For the y endpoint reduction, differentiation gives exactly

`D_B = .44/(1+S^2) [e/sqrt(1-B) + (e-.11B/sqrt(1-B))/S]`.

This is positive and increases as S decreases: both displayed positive
terms and the prefactor have that monotonicity. Thus D_u increases and
the secant slope decreases with y. The four `(gamma,y)` endpoint pairs
are sufficient. The stationary radii exceed .94, where the shape-B
correction is already zero. They are below 1 and above .70, so the
unblended low-arm formulas used in the offset computation are the
actual ones there. All assertions in `V174.py` passed, including
`.325836 < sigma < .330232` and `.002015 < c(l) < .002052`.

## 2. V176: one lift, normalized derivatives and exact finite domain

The algebraic identity

`P_hat-P = c r M g - U(h_hat^2-h^2)`

follows from `T=c r M g/[2(Uh+W)]` and `h_hat=h+T`. The radial tent is
continuous and zero at .77 and 1.32. Its value is one on [.966,1]. The
support blend is independent of angle here because the actual moving
shoulder begins at `.25820 > 1/sqrt(15)`. This is essential to the
derivative formulas. V176 replaces the historical active lift once; it
does not add a second V149/V161 lift.

The singleton increments in V176 §2 follow by differentiating
`2WT-UT^2` and subtracting the changed height-gradient square. The
angular cross term is absorbed in the same positive coefficient E;
this yields the printed `X^2/(4E)`, `XY1/(2E)` and `Y1^2/(4E)` terms.
In the code T, T_s and T_x are divided by r, T_z by r_z, X by r and Y1
by `r r_z`. Every restored power of r agrees with those identities.
These formulas have continuous extensions at r=0 and r_z=0; no division
by a vanishing physical factor occurs in the interval test. On the
constant-angle portions, both U_x and c_x are zero as required.

The replay covers all 10 radial pieces, both moving/constant angular
slots, and 8 by 8 subintervals in s and r: **1,280 boxes**. Each box
retains the whole allowed c interval and d interval. The tent and
shape-B breakpoints are all present. The tenth-root bisection encloses
the positive root by exact integer comparisons; its initial upper
bound 2 is valid on 1≤s≤1.32. Other operations use outward integers at
scale 10^12. The relaxed `b chi` interval contains the actual sharp
contact range. The reference clip is inactive on this lift support,
so its Young coefficient is exactly bounded by the printed d interval.

The eight global output maxima in millionths are

`4084, 14606, 28211, 8821, 9285, -190105, 3278, -209477`.

These certify every bound in V176 §3, in particular `E>.1901`,
`Uh+W>.2094` and `T≤.003278r`. The original only prints these maxima;
the new checker explicitly asserts all eight claimed thresholds and
checks the full row list. The primitive `.00834K` price and slot cap
t<.575 were also checked by exact squared/root enclosures. The primitive
persists outside the radial support of T, as required by the final field.

## 3. B189/B204: the common f and the signed covariance

The physical f is still T175's fixed pair of broken lines with the
support blend r. V176, T176, T198, T201 and the two pressure additions
change other components, not f. Both low and high arms are maxima of
their respective affine extensions. All high slopes exceed the low
slopes and both start at .39, hence `f_H≥f_L`. The blend is increasing:
its derivative is at least `(2-.18-.40-.30) beta≥0`. Increasing a
support endpoint decreases beta and increases f. Therefore origin .25
and shoulder .96 give the pressure-independent upper envelope needed
at this actual contact.

Each of B155's three quadratic envelopes applies on the **entire**
nonnegative `(s,z)` domain, not just its historical y row. I ran
`B155-majorant.py` successfully. On the transition strip its reverse
discriminants cover every low/high affine pair; below the origin the
z derivative and convexity give the pure high case; above the shoulder
the unrestricted z minimum gives the pure low case. The s=0 endpoint
follows by continuity. Consequently B204 may legitimately use the
second envelope throughout its own y window.

The range-independent positive form J and its signed projection are
derived in `angular-foundations.md` §2. Applying the same positive
ordinary form to `s-m_s p` and `1-p` gives

`H_*≤L+sqrt(r'(L-2w))+2U`,
`E[s(q-p+B)]/b²≤sqrt(r'(L-2w))+U-m_s w`.

The angular test is centered first with respect to s and then with
respect to q, as in B189. The scalar inequality paying its radial
part has remainder `(1.25-t)s²-t²s+t³≥0` for 0≤t≤1; its discriminant
is `5t³(t-1)≤0`. It uses P=.254 afresh. The Young coefficients cancel
k and D_G exactly. The removed means from the signed projection combine
to `-b w E(sx)`, and `B m_s²≤b E(sx)` makes the corresponding variance
term favorable. No positivity of the separate signed angular summand
is assumed.

After this cancellation, one gets

`(2-B)h_c ≤ C+(2Bm_s+gamma)U`.

The potentially troublesome negative `BL` and w terms are simply
discarded in the favorable direction. The bootstrap `h_c<.077`,
`Es>.93`, and the mu lower/upper endpoints used by B189 all pass the
new exact checks. The two B204 Es floors `.948` and `.958`, the `.372`
upper mu bound and the polynomial lower mu bounds also pass; their
cubes are exactly the constants appearing in the programs.

`check-mean-algebra.py` independently expands the covariance substitution
and verifies B136's formulas for C_star, alpha and K_star and the stable
numerator used by all three programs. Before AM–GM, the coefficient of
gamma in the quotient is exactly `m_s L/2≥0`. If the reciprocal remainder
is nonnegative, the expression is convex; if negative, it is increasing.
Thus the mu endpoint reduction is valid. At fixed mu the estimate is
affine in w before AM–GM, and increasing in V_A. The negative-alpha
bound follows from
`-1.05+1.5B-(1+B/2)b²w`, safely negative at B<.065. A positive final
polynomial sign therefore also proves K_star>0 and justifies AM–GM.

The existing exact replays, inspected against these formulas, give:

| conclusion | exact polynomial tests | least reported Bernstein coefficient |
|---|---:|---:|
| B189: Ef<.515 | 12 | >.01244588608 |
| B204: Ef<.511, .79≤y≤.87 | 16 | >.00785803771 |
| B204: Ef<.509, same window and L/T≤.390 | 16 | >.00246539801 |

These are one global mean, with no local selector choice. In particular
`.509` is **not** the unconditional cap. The manuscript's
`.201≤a≤.21820` window lies inside `.79≤a/b≤.87` for the entire rounded
pressure aperture; both endpoint inequalities pass exact checks.

## 4. Evidence and remaining dependency boundary

New evidence is in `replays/calibration/`: unchanged original
`V174.out`, `V176.out`, `B155-majorant.out`; the two independent check
programs and their outputs; and `check-calibration.json`, which records
**40 strict rational checks**, the V176 row audit and hashes of every
calibration source used. Sympy was used only for exact symbolic algebra
and the original exact-rational majorant check. No statistical or
floating numerical sampling certifies a sign here.

B189/B204's moment inputs are R184/R184a/R192/R193/R195 and S98zzt;
the pressure tie is B158 and the ordered-contact reduction. Those are
separate previously assigned foundations, not consequences of this
calibration check. The present argument uses `da²<1.318`,
`T<.88(da²-1+B)`, `L/T<.870`, and the `1.98` angular second moment;
B204 additionally uses the three stated rank tiers and, only for its
smaller cap, `L/T≤.390`. It does not use the spatial/derivative sectors
which consume these mean caps, so no circular field-sign premise is
introduced.

For the current supplement, keep the sharp-pressure invocation and the
single-lift source map already added. Equation `lg-mean` can now cite
this completed calibration/mean verification instead of leaving the
mean step as an unaudited input. No change of constants, field, domain
or global payment is needed.
