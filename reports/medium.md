# Medium-pressure audit: .15 < b <= .22

Audit date: 17 December 2026. Reference: `base-edition`. Owned outputs: this report and `../replays/medium/`.

## Verdict and limits

**Updated after the requested analytic follow-up: the medium-pressure chain passes this independent mathematical audit, conditional on the separately assigned shared upstream foundations.** The local analytic paths left unverified in the first pass have now been read and reconstructed, with additional exact/directed checks below. No fatal local error or counterexample was found. One normalization typo in R260-full-gradient is identified and corrected in the reconstruction. This is not formal verification, a global Gaussian-theorem verdict, or an equality classification.

The most useful reproducibility repair is that the original G308, G309 and G310 replay scripts merely print polynomial coefficients and tail sizes: their only assertion concerns polynomial degree. A successful process exit does **not** certify the required sign. I added exact, sign-asserting Bernstein checks for all 36 terminal faces and exact checks of the claimed affine/concavity reductions. The faces are actually positive in a single Bernstein interval each; no dimension or body search is necessary. G305's .006 variance allowance is included before asserting positivity.

No required terminal/suffixed prerequisite remains unrecovered among the specifically identified downloads. Fourteen originals were fetched to the owned replay directory; provenance is in `fetched-provenance.json`. These are `V271.md`, `V272.md`, `V273.md`, `V274.md`, `V274a.md`, `V275.md`, `V276.md`, `V279.md`, `T260a.md`, `T260b.md`, `T260c.md`, `T263a.md`, `T263b.md`, `T266a.md`. In particular, these T suffixes are separate files, not subsections of the unsuffixed files. V277's optional extension to y=.775 is unnecessary here, because the active .22 chain supplies y>.78.

## What is being excluded

This is an exclusion of an **actual positive T133/T240 maximizing hazard contact** on its smooth compact centrally symmetric convex essential core. It is not an exclusion of every stationary convex body. Put n=d+1, where d is the tangent dimension; n is neither the prescribed ambient dimension nor the knot rank k. The opening inputs include ordinary even volume stability, positive b, D>0, the actual exterior identity, a<x_*<b, and y=a/b in [1/2,1). Those geometric/reduction premises remain a shared-foundations dependency.

T244 §1 does supply the unshifted odd form from ordinary even stability: for odd g with E(g nu)=0, the n components of g nu are centered even tests, and their summed form is E|grad g|^2-Eg^2. Subtracting the position regression gives the general unshifted form. No positive odd gap is imported into the .18 route. In the .20/.22 routes the positive gap is used only after a tangent-dimension ceiling has been proved. Its Schur/regression application is T213, a separate analytic input.

The knot floor is strict, b>1/sqrt(k), so the integer floors at b<=.18,.20,.22 are respectively k>=31,26,21. The exact pressure endpoints are covered: .18 belongs to both neighboring routes, .20 belongs to both neighboring routes, and .22 belongs to G309/G310. This assignment begins strictly above .15; the .15 endpoint belongs to the lower-pressure assignment.

After the terminal-entry bounds have been obtained, the following are safe finite effective ranges, derived directly from d=(1+D-b^2 y)/(b^2 y^2). They are **consequences of entry**, not prerequisites used to obtain entry.

| Assigned pressure | Final entry | Effective dimension | Knot ranks possibly left |
|---|---|---|---|
| .15<b<=.18 | D<.20, y>.80 | 32<=n<=83 | 31<=k<=82, with k+1<=n |
| .18<=b<=.20 | D<.188, y>.78 | 27<=n<=59 | 26<=k<=58, with k+1<=n |
| .20<=b<=.22, broad | D<.216, y>.78 | 22<=n<=49 | 21<=k<=48, with k+1<=n |
| same, after G309 | D<.0676, y>.8947 | 22<=n<=33 | 21<=k<=32, with k+1<=n |

The unrounded tangent ceilings are 82.0833334, 58.9853167, 48.6850757 and 32.2244645. G308's deliberately padded D<=.24 aperture already gives d<61.624, hence the d<=65 gap is available even without the stronger D<.188. S22 first gives d<=123 for b>=.18; S23 uses the d<=130 row with sigma=.23, then T263 yields d<=95 and sigma=.30. After narrowing, R262's d<=65 row supplies sigma=.40. The final .22 step has integer d<=32, so T266a's **32** row, sigma=.595, is the correct row; its d<=30 row is not silently used.

## Active dependency chains and interface checks

### Through .18

The active chain is T250 §1/T254 and R139/S98s scalar knot bound; S15 + T259; S16 + T260; R256-fit + R257-soft-square; S17 row A + T260c; S18; S17 row B; S19/S20/S21; R260-full-gradient + corrected T261; G302/G303/G304 and G305. R261-four-faces is an alternative terminal verification and is not needed once G305's exact check passes.

The entry output D<.264,t<.617,gamma<.604,lambda<.31,kappa<1.27 matches S17 A. S17 B is not inferred from A alone: S18 first produces D<.20,gamma<.575,lambda<.29,t<.600. This fits B's independent input caps, and then gives kappa<.986. Both uses refer to the same core.

The support join is important. T260b alone proves y>.971-D only for D<=.167. S21 §4 explicitly supplies the missing .167–.171 strip using S19; at D>=.171, y>.80 implies y>.971-D. I retained this strip; the full two-piece scalar weak-axis replay uses D in [0,.171] and [.171,.20]. Thus the support envelope was not assumed continuous across an uncovered interval.

G305 uses the corrected T261 §3 signed reciprocal estimate, retaining the compensator -v H:L_0. The terminal check subtracts .006 for the remaining variance allowance. In G305 the shell s in the fourth-moment inequality is the **unsheared** shell, while the Hilbert-space norm of the sheared test is a different quantity. I did not replace one by the other. The normal matrix G is generally nonsymmetric; the code and source retain this fact.

### Through .20

The chain is S22/S23 + T262/T263 + R262; R263-moving-cost; S24 + T263a; G306/G307; R264-tightening; V274/V274a + V276 + T264; G308. R263's corrected beta=1.011/.487 is present. Its outputs fit S24/T263a. G307 gives kappa<.50; R264 retains actual gamma in its reciprocal price and yields D<.188,gamma<.585,lambda<.30,t<.61. These are stronger than G308's stated D<=.24,gamma<=.61,lambda<=.31 requirements.

T263a supplies y>max(.78,.966-.960D), which implies G308's weaker max(.78,.966-D). For the linear comparison, its reduction to D<=.195 is legitimate: above .195 the linear right side is below .78; the contradiction establishing y>.78 itself forces D<.188046. The positive odd gap is available before V276 is applied. V276 is a replacement joint odd/even estimate and is not added as an independent second copy of G306's same parity slack.

### Through .22

The chain is S22/S23 + T262/T263 + R262; R265-twin-polar; S24a + T263b row 1 + S25; R266-window; T263b row 2; R267-gradient + T265; V275/V279 + V276; G309; T266a + R269-tangent + T267; G310.

R265's D<.313,gamma<.665,lambda<.34,kappa<.745 fit S24a and T263b row 1. The resulting y>.77 meets S25's y>=.75 premise. S25 gives kappa<.46, after which R266 produces the claimed narrow window. Its gamma/lambda caps fit T263b row 2. The bound .9618-.992D is stronger than .959-D needed in V275/T265.

For the small-excess branch of G309, alpha is absorbed into r **before deriving the normal-price bound (309.3)**. This preserves gamma=g+r-1.508 b^2 kappa and only enlarges the relevant error prices. Absorbing alpha after retaining the old negative r coefficient would be invalid; the amended text avoids that error. G310 continues with this enlarged r. Its lambda>.16 step is separate and precedes the improved .595 gap/normal estimate. The R269 projected derivative and T267 trace-adjusted reciprocal are estimates of different terms; no independent copy of one fluctuation is added.

In V279 the three-block selector covers the complete sorted-list domain, including ties; missing entries are padded by zero. The block-size-three feasible polygon is 0.447<=p<=1, .32<=q<=p, whose four listed vertices are correct. The terminal broad branch multiplies its comparison by D only on D>=.0676. D=0 is excluded by the actual-contact premises; polynomial evaluation at zero in the small branch is a harmless closed limit, not a division by zero.

## Independent replay evidence

All decimal input constants are treated as exact rationals, except explicitly directed interval computations at 80 digits. Scripts run sequentially on one process each. Outputs are saved, not inferred from a prior success annotation.

| Script in `replays/medium/` | What it actually checks | Result |
|---|---|---|
| G305-replay.py | Original 16 rational face coefficients via Newton interpolation | Passed; minimum Bernstein entry >.0536884 |
| G308-replay.py, G309-replay.py, G310-replay.py | Original coefficient/tail printing and degree assertions | Exited 0; this alone is not a sign certificate |
| certify_terminals.py | Symbolic rational expansion and positivity of every terminal face | 36/36 passed; no subdivision needed |
| certify_face_reductions.py | Exact lambda affinity, separate r/alpha concavity where used, alpha monotonicity for G308/G309 on padded rectangles | All passed |
| certify_gaps.py | Independent reconstruction from G293's spectral polynomial and radius proof of R262's 65/95/130 rows and T266a's 30/32/34 rows | All six passed; includes active four rows |
| certify_weak_axes.py | Independent f,q polynomials for S21,V274,V275; increasing support ratio and both sides of every support join | All passed; V275 uses one x subdivision only |
| check_entry_tables.py | All seven first-entry rows in S15 and S22: l,K,J,tau,A,L,m,r and next normal ceiling | All directed intervals passed |
| check_s23.py | Five S23 contractions: translated pencil, output gamma/lambda/t, effective normal price, exterior loss and size | All directed intervals passed for the displayed formulas |
| check_signed_prices.py | Every T259/T262 angular scalar-price row, both b endpoints, and final .16 discriminant | All directed intervals passed |

The terminal Bernstein lower margins are: G305 **after subtracting .006**, >.0476884; G308 >.0338484; G309 >.002 (full values in output); G310 >.0662548. Positivity of these scalar polynomials is necessary only after their analytic inequality chain has been established. Their faces are not a finite sampling of pressures, dimensions or bodies.

The active T266a d<=32 radius-quadratic minimum is >4.752e-6; the spectral endpoint margin is >3.87049e-5. These checks use b in [.20,.22] and the first n+1 odd eigenvalue with n=d+1. R262's smallest normalized radius-quadratic margin is >4.5898e-6 in the d<=130 row. No eigenvalues of an unknown surface were numerically estimated.

For the weak-axis scalar comparisons the smallest tensor Bernstein margins are >.00084979 (S21), >.00137031 (V274), >.00688706 (V275 fixed slope). In all three, the derivative numerator of f/(y-x) is positive, so checking the lower support envelope suffices. On the connected subdomain q(D)-m(x-g)>=0, f cannot vanish because the square comparison is strict, and f is positive at x=g. This justifies the positive part instead of incorrectly replacing f_+ by an unrestricted square.

## First-pass limits (historical; local paths addressed in the follow-up below)

The report does **not** independently rebuild all of the following analytic transfers or all their subsidiary scalar constants:

- Shared contact reduction/regularity, scalar knot S98s and R139, R27/T124–125 inverse and exterior moment inequalities, and T213's positive-gap regression implication. These need the other foundation audits, with actual effective n retained.
- T248/T251 and V93/V180's integrated angular price .62; G170/R246's joint regression/derivative estimate. The .18 route's dependence on these is genuine.
- The full S16 and S17–S20 joint-fit algebra, including every matrix covariance and derivative charge, and R256/R257's continuous entry faces. Their source proofs were traced and their input/output joins checked, but this report has not replayed every hand-rounded coefficient in those notes.
- Every Gaussian integral/tail and derivative estimate underpinning T260a/b/c and T263a/b, or every pointwise case in T259/T262. The signed-price scripts verify the concluding scalar maxima, not the preceding pointwise derivations.
- A complete independent derivation of G302–G304's mixed Hilbert-space identities, the R260/R267/R269 derivative bounds, and all T261/T264/T265/T267 matrix-polar constants. The ordinary-stability scopes, noncommuting-matrix conventions, signed compensators and interfaces were examined, but the scalar terminal pass cannot certify those physical bounds for an arbitrary core.

These are **audit limits**, not established mathematical gaps. I found no concrete failed analytic estimate to repair. In particular I have not verified the entire physical chain by merely rerunning its final scalar scripts. A final acceptance decision needs these residual checks or another explicitly complete end-to-end reading.

One small expository clarification would improve V272 §1: for h=nu_e^2/p, let m=Eh and N=E nu_e^2. Centering h by p m gives Q(h)>= (B+2)m^2-4mN >= -4N^2/(B+2)>=-2N^2; one must not silently identify m with N. The normal quotient equation then gives Q(h)<=-(2/3)E(nu_e^4/p^2), proving the stated fourth moment <=3N^2. This supplies the omitted completion explicitly; it does not change the constant.


## Completed analytic follow-up

The requested continuation is recorded in [`analytic-derivations.md`](../replays/medium/analytic-derivations.md). It gives independent derivations of the joint fitted tangent/normal error, signed trace mixture, G302/G303 mixed matrix identity, G304 shear, reciprocal dual norm with its negative cross term, the full reciprocal polar with its variance compensator, ordinary-stability normal fourth moment, covariance clipping, T267 skew/trace savings, R260/R267/R269 derivative projection, and T260/T263 exterior-integral damping and tails. The medium-chain dependencies are now conditional only on the shared upstream geometric/contact, R27/T213, scalar-knot and angular/Simons inputs identified there.

**One concrete source correction:** `src/R260-full-gradient.md:43` writes `Gamma=G:(N-aF)`. It should read `Gamma/b=G:(N-aF)`. The displayed `Ef=bD gamma` immediately above it, G304's formulas, and the numerical consumers already use the correct normalization. No constant or coverage interval changes. I preserved the source and supplied the corrected derivation locally.

New evidence, all passing:

| Script | Additional verification |
|---|---|
| check_s16.py | All five S16 contractions, including signed trace and normal-fit output |
| check_s17_s20.py | S17 A/B and S19 fit/variance rows and S20 repricing |
| certify_s20_tangent.py | Entire moving S20 derivative-fit interval |
| certify_r256_257.py | Full continuous .18 entry ray, matrix prices and opposing faces |
| certify_r263_266.py | Full continuous R263/R265 entry rays and shared polar comparisons |
| static-tightenings.py | S18/R264/R266 opposing faces, G307/S25 normal caps, S24/S24a exterior prices |
| analytic-exterior.py | Exact wedge expansion, directed Gaussian moment averages, derivative bounds, compact radial/cross pairs, unbounded tail and all active mean joins |
| check_polar_inputs.py | T261/T264/T265/T267 matrix norm, fourth-trace, compensator and negative-spectrum constants |
| certify_local_polars.py | Both local/global r branches for T261/T264 eigenvalue and normal estimates |
| certify_polar_prices.py | Piecewise covariance prices and full signed reciprocal completions, including the T267 trace rectangle |
| certify_gradients.py | Full continuous h oppositions for R260/R267/R269 |
| check_shear_bounds.py | Strict negative shear quadratics and scalar reciprocal potential majorants |

The updated analytic conclusion is a conditional pass of CONTACT-PRESSURE-018/020/022 in this assigned medium range, with the same effective-dimension mapping and exact endpoints given above. The first-pass caution about coefficient-printing scripts remains: use the added sign-asserting certificates. The historical incomplete-audit warning above no longer describes the local medium analytic paths; the named upstream prerequisites remain separate.
