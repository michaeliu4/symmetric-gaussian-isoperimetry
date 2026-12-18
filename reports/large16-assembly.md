# Hostile audit of the common 16/17 analytical assembly

Date: 17 December 2026. Scope: `revision/supplement/large.tex`, `src/R294.md`, amended `src/T207.md`, and the source dependencies identified below. No sign program was rerun and no manuscript was edited. This report verifies the analytic assembly and identifies what it still imports; it does not certify the entire collection of finite signs.

## Verdict

The common-field accounting is consistent. I found no extra use of the mean credit, Gauss credit, regression matrix, or selector alternative. The final T207 amendment gives a logically complete **cover**, and the sampled underlying source derivations use the same amended field. A complete cover is not itself proof of all its signs. The conditional conclusion in `large.tex` accurately preserves that distinction.

The original V93 reference is absent as a standalone source, but the new explicit derivation in `reports/angular.md` and the all-rank certificate described in `reports/angular-foundations.md` replace the needed identity and .62 bound. T125 is present under the combined filename `T124-125-INVERSE-NORMAL-REGRESSION.md`; its final block inversion is pressure-independent under the hypotheses actually used here. My initial concern about those sources being missing is therefore resolved, subject to carrying the replacement derivation into the deliverable.

One literal mathematical-typesetting error remains in `large.tex`: the numerator of (lg-reg-square) contains `kappa_i` instead of `\kappa_i`. This must be fixed, although it does not affect the intended inequality.

## 1. The actual field, signs and interfaces

I read T168, T175, V161, V174's role as specified in the contact, V176, T176, T198/T201 prescriptions, T207's final amendments, and the derivative descriptions T208–T210, R203, B196 and T187. The sequential prescription must mean:

1. T168 radial base and pressure ODE, with T175's replaced arms and V161 **shape B**; use the .12 low-f correction.
2. Replace the old offset and old moving shoulder with T207's actual-chord offset, support origin .25 and shoulder origin .25820.
3. Apply V176 once, replacing the older V161/V149 active lift rather than adding a second lift. Keep its primitive at all radii.
4. Use T176's skew with T198's pure-left withdrawal.
5. Apply only T201's six-way minimum decrement on the disjoint right-hand patch, with the neutral P compensation.
6. Add Rank R202's tent and Transport T202's plateau, both to P, without changing f.

The supplement's phrase “keep the low-angle height lift” and the source map agree with this order, but a complete standalone field definition would remove the risk of accidentally applying the historical lift twice.

The physical scalar f is positive: both radial arms start at .390 and increase; the blend r lies in [0,1]. The low height is positive on s≤1 even after shape B (the subtraction is at most .01), and is .89 s^(-.70)>0 above 1. The high height is bounded below by its positive value at s=2.65 (about .65973). V176 adds T≥0 with a positive denominator. T201 subtracts less than .001351 only where the original height is at least .89(1.14)^(-.70), leaving height greater than .81. Thus the amended physical h remains positive. The *whole tuple* should not be called nonnegative: F is nonpositive and c is signed. The necessary nonnegativity is that of the final compensated derivative quadratic, not of each multiplier.

The lift denominator 1−bsχ and the wedge denominator 1−bsx are uniformly positive on their compact supports. On the lift, bsχ<.087; on the wedge bsx<.110. No pole is hidden at a support boundary. The h_L joins match at s=1 because 1.28−.155−.235=.89; the W auxiliary rates also match there. The tent vanishes on its radial and angular edges; the plateau remains constant after 2.65 rather than being removed. The skew's C values match at .94 and 1 and vanish at 1.14. The moving shoulder begins strictly after u=1/sqrt(15), so the narrow interval (u,.25820) correctly has D_f′=−.035 with constant z0.

At a max/min equality set, the compositions of the two locally Lipschitz branches have equal weak gradients almost everywhere on that equality set. This justifies selecting either applicable formula after composition with the physical fields. It does not assert equality of all parameter-space derivatives across a seam. The sources and supplement use the correct weaker assertion. Compactness and H>0 imply s>0 with a positive minimum on each fixed core; no singular normalization is being integrated at s=0.

## 2. What T207 proves and what its cover assumes

The early open entries in T207 §§2 and 4 are explicitly superseded by §5. They are not current holes. The amended short sector is Rank R202, including its low rows; its scalar improvement alone is insufficient for derivative positivity. The final tail pieces are:

- x≤.25820: T209, mixed support through .93, all singleton slots and distinct triples; B196 supplies pure support.
- .25820≤x≤.38: R203 through z=.745; T210 above .745 for tested slots t≤.50; B196 for complementary large slots and pure support.
- x≥.38: B200 below .65, T208 for small slots above .65, and B196 for large slots and pure support.

For a distinct triple the alternatives “one slot at most .50” and “one slot at least .50” cover it; the hypotheses of the chosen local distinct test must still be used. The x=.38, s=2.40, .65<z<.745 seam has applicable tests on either side. Reciprocal intervals include zero, so the tail claims are not finite-radius truncations.

I checked the key analytic transfers in the source prose: T209 pays the primitive after the lift has ended; B196 does likewise. R190 proves the improved .006375 primitive loss from a two-axis bound in dimension at most 48, enough for d≤47. T208 enlarges the **entire** squared height differential to the reference metric on the tail. T210 holds N fixed when lowering C, retains XL before the tangent step, and pays the resulting angular square before its final dual estimate. R203 similarly distinguishes L0 before the U shift from L after it; its completion formulas agree with those in the supplement. T201 differentiates the actual six-branch wedge, rather than importing an unmodified T199 proof on its support.

This is not an independent source-to-executable audit of every invocation in T207. In particular the finite conclusions for R196–202, T192–206, B196/B200/B201 and all their branch lists remain assigned finite inputs. Their scripts passing does not dispense with matching their field formulas, seed domains, off-slot reductions and error conventions. The supplement currently states exactly that conditional boundary and should continue to do so until those individual audits are assembled.

## 3. One global regression

The last section of `T124-125-INVERSE-NORMAL-REGRESSION.md` derives the lower block inequality for arbitrary even h from ordinary stability and M−bZ>0. Its earlier half-mass pressure restriction is not used in that final inversion; the final paragraph expressly states the general hypotheses. Here Z≤.73M gives M−bZ>0 because .73b<1.

The identity H_h=E[hA²+ν⊗A∇h] has the correct tensor order; its expectation is symmetric. For D=M−bZ and R_h=H_hD^(-1), replacing D by E[A(1−b min(A,L_c))] returns the positive error bE[A(A−L_c)_+] once. The orthogonal tangent and normal vectors in the square completion give precisely h²κ_i³+κ_i|∂_ih|². Thus the derivative metric is 1+bκ_i/d_i, which is larger than 1/d_i above the clip. The supplement retains the correct coefficient. Local measurable clips require no differentiation and no patchwise reoptimization of R_h.

S98zzu proves the .072 norm price using scalar upper and lower height hypotheses, not monotonicity of a noncommuting operator norm. V176's lift affects only the low arm; the cited low-arm upper margin .07859 remains below .085. The unchanged high-arm estimate remains valid, and T201's h>.81 preserves its lower hypothesis. Those modifications therefore do not invalidate the regression input. This remains conditional on S98zzt's actual moment aperture and the S98zzu matrix-polynomial certificate; I have not independently rerun that certificate.

## 4. Mean credit and selector

For m=Ef, Ep=1, Lp=2p−B, expansion of ordinary stability on f−mp gives exactly the displayed centering inequality. Expanding the additional f_* terms then leaves f_*²Λ and **includes** B(m−f_*)². There is no second mean allowance. Stability on p−1 gives 2E(p−1)²≤Λ, so EΔ_f≤(.2401−f_*²)Λ since B>0 implies f_*≤.49.

B189 uses a new .254-pressure covariance estimate rather than transplanting the old quarter-pressure numerical constants. B155's pointwise quadratic envelopes apply to the unchanged f for every shoulder at most .96 and support origin .25; its monotonicity argument has the right direction because f_H≥f_L and r increases. B204 uses the same global mean and its second quadratic envelope; it does not define a different field on an a-window. The supplement's stated window is safely inside its ratio window: .201/.25342>.79 and .21820/.25083<.87.

The analytic shared signed projection used by B189 is reconstructed in angular-foundations §2 from the single positive form J; its signed angular summand is not incorrectly assumed nonnegative. The R193 low-ratio branch and R194a complementary branch concern a global moment choice. They cannot be selected pointwise. The final assembly respects this. R194a's six initial intervals, including the added lowest strip, and its finite endpoint/tangent tests remain separate replay inputs, not consequences of the assembly algebra.

## 5. The single Gauss density and drift identities

The replacement derivation in `angular.md` explicitly defines the tensor whose Gaussian divergence contracts with the Codazzi tensor C to give P_G, proves EG=−EP_G, and expands its singleton contribution. That contribution agrees term-for-term with T187's expression: the C_ijj multiplicity is three and the tested slot is arbitrary. The all-distinct coefficient is bounded below by −1/3. The replacement .62 certificate is pointwise in these decomposed jets, not merely an integrated bound, so it suffices for −P_G≤.62K as required by the unsigned sector tests. Its geometric derivation requires neither a pressure range nor stability; convexity, smoothness, stationarity and compact integration suffice here.

For the amended drift pair, direct substitution gives

`P_s° sδ + P_v° J = sδP − bs³F(xz−a) − UJ`.

The c terms cancel exactly. Integrating Ds=K/s−sδ and D(sz)=−J pays the three opposite scalar terms. The normalized Simons hinge has expectation bs³νJ_g. The persistent primitive's expectation is 3bE[s³(.38)(χ−u*)V]≤0; its derivative losses must remain local costs even beyond the height support, as T209/B196 indeed prescribe.

Combining the block regression with these identities and the centered mean proves (lg-global-upper), once the full derivative expression is defined as in R294/T187. Integrating a pointwise local bound against this **same P_G** only once gives E Kcal≥.006EK+.04675EG. With the two scalar lower bounds, the final inequality and strict tube contradiction follow in the stated direction. No extra .012G, .03475G or .04675G remains for reuse.

## 6. Concrete delivery requirements and remaining limits

1. Correct `kappa_i` in (lg-reg-square).
2. Include the explicit field definition or a versioned, unambiguous source map specifying that V176 replaces the old active lift. The currently conditional phrase “fixed data accompanying the finite comparisons” does not itself define all arms, P0, Ω, X_b/Y_b, g and ν for an independent reader.
3. Include the new Gauss-density derivation and pointwise .62 certificate in the proof supplement, or cite their exact included location. An integrated EG≤.62EK statement alone cannot justify the local unsigned-to-signed conversion.
4. Name the final pressure-independent block of T124–125, rather than citing its half-mass numerical theorem at this larger pressure.
5. Retain the exact contact bounds when invoking V176: its stated certified pressure interval ends at .25341739, whereas the rounded assembly aperture allows .25342. The actual V174 contact supplies the sharper bound. Either state that sharper input at the invocation or re-enclose the lift at the wider bound. This is a scope precision requirement, not an exhibited failing inequality.
6. Final acceptance still needs the individual finite source/replay audits and the moment aperture, selector, and strict tube comparison. I have not independently checked every S98zzt/R184–195/R192/R273 prerequisite, all mean-envelope signs, all scalar spatial packages, or every T207 executable branch. These are genuine remaining verification dependencies for this reviewer, not discovered counterexamples.

Under those identified inputs, the common analytical assembly passes this hostile read. No new research, acceptance, or publication conclusion follows from this scoped audit alone.
