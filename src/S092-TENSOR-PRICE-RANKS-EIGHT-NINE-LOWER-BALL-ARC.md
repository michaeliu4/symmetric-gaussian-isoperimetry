# S092. Exact angular tensor price in essential ranks eight and nine on the lower ball arc

Stability's S81, using [S091](S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md). Independently the coordinator rechecked all fifteen spectral clipping brackets and the polynomial Bernstein minima using exact rational BigInt. The minimum outer bracket gap was 0.00011820168067, the sign minimum 0.0000242584438754. This proves the angular cost used in the next stage, not the final contact exclusion.

## S81. A uniform price for the degree-two angular part on χ₃ contacts in ranks 8 and 9

Continue with S80. Throughout this section assume a compact smooth centrally symmetric convex stationary core with H=u−b and ordinary even volume-preserving stability, with
    τ₃₄≤m≤.630, P=j₃(m), 0<b≤b₃(m).
The hazard at τ₃₄ supplies b>.521 for n=8 and b>.514 for n=9 (G74). R27 supplies b≤.667 or .633 respectively. In the rows below C≤C* follows from R87, or R77 on [.611,.667] for rank eight. These are the only additional hypotheses on the covariance argument. Put a=‖T−U I/n‖²_F with S80 notation. Then
    a+(U−nη)²/n ≤ A.                                                      (81.1)
Decimal entries are exact rationals. β₀,β₁ denote the spectral endpoints used for the check, not the pressures; γ=γ₀+γ₁D.

    row   n   b₀    b₁    C*     η        γ₀       δ         γ₁       A      β₀     β₁
    1     8   0.521 0.54  2.513  0.30875  0.39911  0.13078   -0.0417  0.16   0.211  1.577
    2     8   0.54  0.55  2.513  0.31425  0.41512  0.14582   -0.04477 0.144  0.22   1.515
    3     8   0.55  0.56  2.447  0.31725  0.4272   0.15554   -0.04695 0.137  0.231  1.438
    4     8   0.56  0.57  2.447  0.32025  0.44017  0.16582   -0.0487  0.129  0.236  1.411
    5     8   0.57  0.58  2.447  0.32339  0.45402  0.17704   -0.05044 0.12   0.24   1.384
    6     8   0.58  0.595 2.368  0.32675  0.47177  0.19033   -0.05286 0.114  0.255  1.304
    7     8   0.595 0.611 2.368  0.33175  0.49809  0.2119    -0.05548 0.1    0.263  1.268
    8     8   0.611 0.637 2.294  0.34125  0.47543  0.18915   -0.05024 0.086  0.282  1.182
    9     8   0.637 0.667 2.245  0.36075  0.28017  0         0        0.049  0.305  1.092
    10    9   0.514 0.54  2.445  0.29675  0.42985  0.14562   -0.04083 0.149  0.214  1.551
    11    9   0.54  0.55  2.445  0.30475  0.45328  0.17078   -0.04508 0.122  0.227  1.466
    12    9   0.55  0.57  2.352  0.30825  0.4724   0.18433   -0.04738 0.116  0.242  1.373
    13    9   0.57  0.58  2.352  0.31492  0.5      0.21193   -0.05073 0.091  0.253  1.316
    14    9   0.58  0.605 2.272  0.31975  0.51378  0.21953   -0.05124 0.084  0.269  1.239
    15    9   0.605 0.633 2.272  0.32825  0.58632  0.28141   -0.05456 0.055  0.282  1.181

Proof of (81.1). It is exactly the final inequality in the proof of S80. Here are details for checking (80.3). Use z for β, J=1−b₁ z+z²,
    d₋=1+3z²−(b₁+2/b₀)z,  d₊=(C*−2)z/b₀.
At both β₀ and β₁, d₋−d₊ exceeds .00011 (minimum over the table >.000118); the quadratic's vertex lies between them. Thus restricting to β₀≤z≤β₁ is valid. At either d=d₋ or d=d₊ put y=γ₀z+γ₁d. After multiplying the slack of (80.3) by zJ² one obtains
    (Az+δd−y)J²−nz(z−ηJ)²+ny z² J−nδ z⁴ J.
It is positive: split [β₀,β₁] at its interior points of
    .24 .26 .28 .32 .4 .55 .65 .70 .75 .80 .85 .90 1.
On every piece the Bernstein coefficients of degree 16 are >.0000242, with the smallest from row 13, d=d₊. One direct recurrence-free check for powers zʲ on [l,h] uses coefficient i equal to [xʲ](1+lx)^(16−i)(1+hx)^i / binom(16,j). No search over normal tensors or shape spectra is used.

In particular, the angular bound (92.3) in Transport T92 applies for these rows with
    m*=.624, P*=.5245, U*=nη, c=m*−P*η, z=2.7,
and replacing the final bracket by
    .529(n+4)A/(4n)+.00051.
Indeed .52087<P<.529, |m−m*|≤.006366, |P−P*|≤.0045 and η<.4. The same completion of the square uses
    (4.6·.006366+.0045·.4)²/[.52087(4−4/12)] < .00051.
This is the role of the strengthened U-dependent cost in (81.1). In (92.3) take any h≤u, h>0, with the listed z replacing 2.35.
