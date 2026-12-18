# R088. Refined long supports near the remaining rank-five through rank-seven contacts

Rank-lane R89 and R89a, using the analytic method of [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md), [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md), [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md), and the [low-pressure input packet](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md). These are independent **radius and trace** estimates, not a cost/profile comparison. The coordinator independently reproduced all six covariance quartics, variance margins, long-pole bracket and rolling interfaces, and the four polar signs at each pressure endpoint using [exact BigInt arithmetic](R088-rational-support-replay.js).
 
## R89 (Rank). Refined compact shoulder supports

In the same smooth compact even-stable stationary centrally symmetric convex setting as R75, use the following pressure-only parameters in the R71–73 proof. Each row gives a strict upper bound L₀ for the circumradius and b₀ for 3−Eq. Use the same coefficients and order, splitting at x and at 1.6 exactly as in R75. These are support bounds only.

| row | n | pressure range | L₀ | y₀, b₀ | U bracket | c, v | η, λ | a₁, a₂, a₃ | x |
|---|---|---|---|---|---|---|---|---|---|
|1|5|[0.62,0.646]|7.8|0.065,2.617|[1.658,2.349]|1.7342,0.3959|0.139,0.0869|0.1005,0.0841,0.8019|0.32|
|2|6|[0.61,0.632]|8.5|0.068,2.526|[1.931,2.575]|1.8988,0.4744|0.126,0.0725|0.102,0.0862,0.8413|0.32|
|3|7|[0.59,0.62]|9.1|0.068,2.454|[2.163,2.78]|2.0397,0.566|0.117,0.062|0.1103,0.0877,1.1213|0.32|
|4|7|[0.6,0.62]|8.8|0.073,2.429|[2.223,2.78]|2.0411,0.5642|0.121,0.0621|0.1068,0.0888,0.7992|0.32|

The smallest coefficients of the R71 quartic, upper-endpoint variance polynomial, and four hinge signs (simultaneously at both pressure endpoints for the latter four) exceed:

    1: 0.0067, 0.2436, 0.0176, 0.735, 0.1692, 0.4766
    2: 0.0303, 0.2487, 0.0306, 0.7246, 0.3062, 0.5934
    3: 0.0153, 0.294, 0.0142, 0.7505, 0.1915, 2.1084
    4: 0.0033, 0.3001, 0.0276, 0.5435, 0.1857, 0.458

As in R75 the respective possible square costs for using μ₊ in the variance numerator are at most 0.1038, 0, 0, 0, within the second-column margins.


## R89a (Rank). Rank five lower strips

In the same smooth compact even-stable stationary centrally symmetric convex setting as R75, use the following pressure-only parameters in the R71–73 proof. Each row gives a strict upper bound L₀ for the circumradius and b₀ for 3−Eq. Use the same coefficients and order, splitting at x and at 1.6 exactly as in R75. These are support bounds only.

| row | n | pressure range | L₀ | y₀, b₀ | U bracket | c, v | η, λ | a₁, a₂, a₃ | x |
|---|---|---|---|---|---|---|---|---|---|
|1|5|[0.595,0.62]|8.4|0.057,2.653|[1.569,2.334]|1.7004,0.4215|0.128,0.0858|0.0901,0.0776,0.8198|0.26|
|2|5|[0.588,0.62]|8.6|0.055,2.662|[1.546,2.334]|1.6955,0.435|0.124,0.0822|0.087,0.0754,0.7583|0.26|

The smallest coefficients of the R71 quartic, upper-endpoint variance polynomial, and four hinge signs (simultaneously at both pressure endpoints for the latter four) exceed:

    1: 0.0166, 0.2715, 0.0287, 0.4553, 0.2062, 0.5419
    2: 0.0174, 0.3692, 0.0292, 0.5301, 0.2151, 0.375

As in R75 the respective possible square costs for using μ₊ in the variance numerator are at most 0.2612, 0.3231, within the second-column margins.
