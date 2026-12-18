# G102. Rank-six contact exclusions in effective ranks thirteen through twenty

These are the last scoped compact-core exclusions in the [G097 aperture](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md). The angular and Taylor transfer is [G099](G099-CHI6-CONTACT-EXCLUSION-RANKS-TWENTY-FOUR-TO-TWENTY-NINE.md) (Geometry G94); the retained exterior-hazard caps are [R115](R114-115-CHI6-SHARP-SUPPORT-AND-HAZARD-PRICES.md). The remaining rank-13 central interval has its separate [V073 proof](V073-CHI6-RANK-THIRTEEN-MIDDLE-PRESSURES.md). Author and coordinator ran all 61 exact witness rows listed below (12+18+16+13+2); all four Geometry outputs match line by line and Variations' two V073 rows agree as well. This is a pointwise scalar sign package within the stated hypothesis and not an assertion about nonconvex fixed-ambient contenders.

## G96. Sixth branch: 19–20

In G94's exact scope take instead
     
    n   successive pressure boundaries                 upper radius
    19  .3566  .37 .38 .39 .40 .42 .4473              24.7
    20  .3545  .37 .38 .39 .40 .42 .4365              25.5

All hypotheses and bounds of the G94 arithmetic transfer still hold, with R111–113 as stated there. Now in each rank the common angular compensator is replaced **only** on the pressure strip [.40,.42]; this is a second set of coefficients, not a change to the comparison. The S71 multiplier is zero. The same replay (G102-chi6-ranks-19-20-replay.py, .out) has all spectral coefficients \(>1.83\cdot10^{-6}\), C feasibility margins \(>9\cdot10^{-9}\), \(B_i(Jv)>.000019 B_i(J)\), normalized angular coefficients \(>10^{-5}\), depth at most eight. Thus ranks 19 and 20 are excluded under G097's contact hypotheses.

## G96b. Sixth branch: 17–18

Still in G94's exact scope take 
     
    n   successive pressure boundaries                         upper radius
    17  .3614  .37 .38 .39 .40 .41 .42 .43 .44 .4493           23.1
    18  .3589  .37 .38 .39 .40 .41 .42 .43 .44 .4493           23.9

R111–113 supply the same G94 inputs. In rank 17 change angular coefficient sets after .40 and .42; in rank 18 change after .39. Again the S71 multiplier is zero. The same bounds as G94 apply. With the eighteen data rows of G102-chi6-ranks-17-18-replay.py, the spectral coefficients are \(>1.81\cdot10^{-6}\), C feasibility margins \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients \(>10^{-5}\), depth at most nine (G102-chi6-ranks-17-18-replay.out). Thus this pair of ranks is excluded under G097's contact hypotheses, including the stated nonround lower-knot cases.

## G98. Sixth branch: 15–16 with the exterior curvature cap

Use G94's contact comparison, with one further input on designated intervals: **R115** at the upper pressure gives a cap \(C_*\ge3-Eq\) whenever \(P/(1-m)\ge1.305\). This follows here by G097's lower knot and increasing \(H_6\). For all other intervals use R113 at the lower pressure as in G94. In particular this stronger estimate is an input about convex cores in this aperture, not about general symmetric sets.

    n   successive pressure boundaries                          upper radius
    15  .3670  .38 .39 .40 .41 .42 .43 .44 .4493               21.4
    16  .3641  .38 .39 .40 .41 .42 .43 .44 .4493               22.3

The \(C_*\) caps in order, marking R115's upper-end values by brackets, are

    15   2.516  2.474  [2.214 2.250 2.286 2.322]  2.294 2.256
    16   2.484  2.429  [2.221 2.257 2.293]  2.276 2.237 2.201

Radius and support inputs are R111 and R112 as before; the angular fields may vary by row. All G94 bounds apply, with S71 multiplier zero. With G102-chi6-ranks-15-16-replay.py and .out the same exact spectral test yields coefficients \(>1.78\cdot10^{-6}\), C feasibility margins \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients \(>10^{-5}\), depth at most eight. These sixteen rows therefore exclude effective ranks 15 and 16 in G097's contact aperture, including the analogous conditions on nonround lower-knot cases.

## G99. Sixth branch: 14 and the complementary pressures of 13

Use the same G98 procedure. The rank-13 central strip \([.41,.43]\) is treated separately by V73; **the semicolon leaves this interval out** of the present certificate.

    n   successive pressure boundaries                          upper radius
    13  .3740  .39 .40 .41 ; .43 .44 .4493                     19.6
    14  .3703  .38 .39 .40 .41 .42 .43 .44 .4493               20.6

Again marking the upper-pressure R115 bounds by brackets and taking others at the lower pressure in R113, use

    13   [2.162 2.198 2.235 ; 2.342 2.377]
    14   2.546  2.518  [2.207 2.243 2.279 2.314 2.350]  2.316

All G94 bounds apply; again w vanishes. The thirteen exact rows in G102-chi6-ranks-13-14-complementary-replay.py and .out yield spectral coefficients \(>1.77\cdot10^{-6}\), C feasibility margins \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients \(>10^{-5}\), depth at most eight. Thus these rows and V73 exclude effective ranks 13 and 14 in G097's stated aperture (including the analogous nonround lower-knot cases). G93–96b and G98–99 with V73 now span ranks 13–34, **not** ranks 7–12. This is still an explicit, arithmetic-heavy contact argument, not a computation-free solution.

## Replay files

- [19-20 exact checker](G102-chi6-ranks-19-20-replay.py), [output](G102-chi6-ranks-19-20-replay.out).
- [17-18 exact checker](G102-chi6-ranks-17-18-replay.py), [output](G102-chi6-ranks-17-18-replay.out).
- [15-16 exact checker](G102-chi6-ranks-15-16-replay.py), [output](G102-chi6-ranks-15-16-replay.out).
- [13-14-complementary exact checker](G102-chi6-ranks-13-14-complementary-replay.py), [output](G102-chi6-ranks-13-14-complementary-replay.out).
- [Rank 13 central exact checker](V073-chi6-rank-13-middle-replay.py), [output](V073-chi6-rank-13-middle-replay.out).
