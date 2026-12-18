# R087. Lower-pressure pole and trace estimates in essential ranks five through nine

Rank-lane notes R85, R87. Apply the same proof and rational endpoint polynomial conventions as [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md), [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md), [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md) and [R083](R083-LOW-PRESSURE-RANKS-FIVE-TO-SEVEN-SUPPORT.md). The rank-eight extension adjoining R87 uses the middle/higher rows of [R081](R081-SUPPLEMENTARY-POLAR-RADIUS-BOUNDS.md). These are support inequalities, not independent mass-branch or minimizer theorems.

## R85 (Rank). Compact rank 5–7 lower-pressure apertures

In the same smooth compact even-stable stationary centrally symmetric convex setting as R75, use the following pressure-only parameters in the R71–73 proof. Each row gives a strict upper bound L₀ for the circumradius and b₀ for 3−Eq. Use the same coefficients and order, splitting at x and at 1.6 exactly as in R75. These are support bounds only.

| row | n | pressure range | L₀ | y₀, b₀ | U bracket | c, v | η, λ | a₁, a₂, a₃ | x |
|---|---|---|---|---|---|---|---|---|---|
|1|5|[0.5567,0.59]|9.7|0.047,2.701|[1.442,2.317]|1.6524,0.5|0.109,0.0686|0.0887,0.0636,1.1954|0.18|
|2|5|[0.589,0.646]|9.4|0.055,2.662|[1.548,2.349]|1.7081,0.4406|0.113,0.0671|0.0869,0.0681,0.8242|0.24|
|3|6|[0.542,0.575]|10|0.047,2.637|[1.644,2.542]|1.8179,0.5362|0.105,0.0594|0.0869,0.0688,0.8273|0.19|
|4|6|[0.574,0.632]|9.8|0.056,2.586|[1.775,2.575]|1.8772,0.5159|0.108,0.0616|0.0867,0.0708,0.6988|0.24|
|5|7|[0.5309,0.564]|11|0.047,2.577|[1.854,2.748]|1.9746,0.633|0.095,0.0521|0.0869,0.069,0.9481|0.19|
|6|7|[0.563,0.62]|10|0.057,2.514|[2.015,2.78]|2.0303,0.5907|0.105,0.055|0.0918,0.08,0.7556|0.24|

The smallest coefficients of the R71 quartic, upper-endpoint variance polynomial, and four hinge signs (simultaneously at both pressure endpoints for the latter four) exceed:

    1: 0.0155, 0.7853, 0.037, 0.0883, 0.3319, 2.686
    2: 0.0308, 0.4048, 0.0719, 0.4755, 0.7671, 0.5033
    3: 0.0053, 0.1961, 0.0265, 0.0412, 0.0296, 0.5144
    4: 0.0094, 0.498, 0.0579, 0.3193, 0.4785, 0.2596
    5: 0.0338, 0.6912, 0.0271, 0.0482, 0.1102, 0.9959
    6: 0.0326, 0.5187, 0.0312, 0.1083, 0.1298, 0.3486

As in R75 the respective possible square costs for using μ₊ in the variance numerator are at most 0.5951, 0.3645, (handled separately), 0.2221, 0.3701, 0.0358, within the second-column margins.

For row 3 only, if U≥1.9 then U(U−μ₊)≥1.9(1.9−.575)>5/2 and the variance numerator needs no square cost. Otherwise E(u−c)²≤(1.8179−1.644)²+25/[4(10+1.644²)]<.523 by completing the square in d U(U−μ)−U²(U−μ)², already enough.

## R87 (Rank). Rank eight and nine lower-pressure compact apertures

In the same smooth compact even-stable stationary centrally symmetric convex setting as R75, use the following pressure-only parameters in the R71–73 proof. Each row gives a strict upper bound L₀ for the circumradius and b₀ for 3−Eq. Use the same coefficients and order, splitting at x and at 1.6 exactly as in R75. These are support bounds only.

| row | n | pressure range | L₀ | y₀, b₀ | U bracket | c, v | η, λ | a₁, a₂, a₃ | x |
|---|---|---|---|---|---|---|---|---|---|
|1|8|[0.521,0.55]|11.6|0.048,2.513|[2.073,2.936]|2.1154,0.6899|0.09,0.0485|0.0873,0.0712,1.0025|0.26|
|2|8|[0.55,0.58]|10.5|0.058,2.447|[2.247,2.952]|2.1457,0.6693|0.1,0.0534|0.0895,0.0785,0.719|0.26|
|3|8|[0.58,0.611]|9.9|0.072,2.368|[2.449,2.969]|2.1693,0.6602|0.107,0.0521|0.1052,0.084,0.936|0.32|
|4|9|[0.514,0.55]|12|0.05,2.445|[2.312,3.117]|2.2502,0.7714|0.087,0.0414|0.0842,0.0748,0.7355|0.26|
|5|9|[0.55,0.58]|11|0.064,2.352|[2.572,3.134]|2.2715,0.7638|0.095,0.0437|0.0942,0.0808,0.7517|0.26|
|6|9|[0.58,0.633]|10.4|0.08,2.272|[2.808,3.163]|2.3071,0.7537|0.101,0.0463|0.1048,0.0849,0.8741|0.32|

The smallest coefficients of the R71 quartic, upper-endpoint variance polynomial, and four hinge signs (simultaneously at both pressure endpoints for the latter four) exceed:

    1: 0.0205, 0.3495, 0.0103, 1.0072, 0.141, 1.3392
    2: 0.0206, 0.314, 0.0282, 0.4158, 0.111, 0.3099
    3: 0.0013, 0.357, 0.05, 0.791, 0.4942, 0.9419
    4: 0.004, 0.3189, 0.0151, 0.8511, 0.0674, 0.3103
    5: 0.0207, 0.3882, 0.0502, 0.2841, 0.3531, 0.3395
    6: 0.0138, 0.4331, 0.0859, 0.5562, 0.7693, 0.6955

As in R75 the respective possible square costs for using μ₊ in the variance numerator are at most 0.1176, 0, 0, 0, 0, 0, within the second-column margins.
