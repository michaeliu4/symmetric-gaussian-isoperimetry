# Narrow replacement for unavailable G270a/G270c references

Private audit repair, 17 December 2026. This does not alter the archived sources.
Both top-level names return 404 at base-edition.
The following applications are enough for S99m and the R320/R322 moment traps.
They follow directly from G267 §§1–2 and the existing G270 large-radius check.

Use the ordinary smooth compact convex positive-contact assumptions of G267,
its same normal residual, and true or virtual center as explicitly there. Keep
C=2.78, omega=4.89, kappa=.38, lambda_shape=1.33, A0=.30,
p=.341 and lower pressure .3176. Put r=C/(4 omega A0) and
h=p h_chi/(4 omega A0), z=(h+p nu_plus)^2/(4r).

| Needed application | a cap | mean floor | center cap | B lower | B upper | t upper | h_chi | covariance X² charge | j | L coefficient |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| S99m, replacing G270a | .272 | .84 | .54 | .14·.31766 | .272·.341 | .978 | .732 | .20 | 1.42 | .254 |
| R320 §2 after its .38 clock | .304 | .87 | .57 | .084 | .104 | .960 | .595 | .13 | 1.60 | .254 |
| R322 §2, as stated there | .333 | .86 | .57 | .266·.3176 | .333·.341 | .960 | .595 | .155 | 1.60 | .257 |

In every row the Y² covariance charge is 2.20. For the same-sign covariance,
use chi lower bounds .145, .2294 and .235 respectively. The lower braces
chi m²-a m-(a-chi m)²/(4chi) are respectively greater than
-.165065, -.102731 and -.130803. Their derivatives in m on the stated
ranges are positive. Multiplying their negatives by 1.182 is less than
the X² charges in the table; multiplying by 1.25 is less than 2.20.
The opposite-sign proof in G270 remains valid because a>=.14, m>=.82 and
t<=.978 in every row; using the weaker G270 constants costs nothing.
The 47-slot shape comparison remains valid when the true dimension is
smaller: only shape slots are padded. The shared-potential threshold in
R306.1 holds at t>.952, .946 and .941, respectively. Also
2-1.25 p t>1.58. The first j is the G270 choice. In the last two rows
n>=.57 gives |2n-1-m²|<=max(.960²-.14,1-m_floor²), which validates j=1.60.

Apply the explicit four G267 coefficients. The rational-interval replay
`g270_repair.py` gives, in row order:

| J0 upper | alpha-beta²/(4 epsilon) lower |
|---:|---:|
| .253226728 | .007050198 |
| .251282841 | .064628914 |
| .256310050 | .037723428 |

Since 2-r>1.526, each application gives
1.526 T <= .30 D + L_coefficient L + W, with the identical harmonic-shell
W and T225 residual. These prove exactly the estimates used by S99m,
R320 §2 and R322 §2. No separate G270c conclusion outside these apertures
is asserted. R320's final advertised G270c reference is unnecessary for
S99o, which derives its own stronger angular estimate.
