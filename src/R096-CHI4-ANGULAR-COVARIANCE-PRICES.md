# R096. Exact rank-four-arc angular covariance prices, ranks 10–15

Use [S091](S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md) and [S092](S092-TENSOR-PRICE-RANKS-EIGHT-NINE-LOWER-BALL-ARC.md) for the S80–81 convention. Geometry and the coordinator independently checked all 32 rows. The latter exact replay checks 15,096 Bernstein ordinates by rational affine expansion and records quartic, trace, endpoint, and polynomial margins. [Script](R096-rational-covariance-price-replay.py) · [Output](R096-rational-covariance-price-replay.out).

## R96 (Rank). χ₄ angular price table in ranks 10–15

For a smooth compact centrally symmetric convex stationary core of effective rank n with ordinary even volume-preserving stability, \(H=u-b,\ b\in[b_0,b_1]\) as below, let \(T=E x\nu^\top\), \(U=\mathrm{tr}\,T\), \(M=E\nu\nu^\top\), \(C=3-Eq\). Then
\[
 C\le C_*,\qquad \|T-(U/n)I\|_F^2+(U-n\eta)^2/n=\|T-\eta I\|_F^2\le A.
\]
These are necessary conditions, no extra direction assumed. All entries are rational; \((\gamma_0,\delta,\gamma_1)\) use the S80–81 dual conventions with \(D=(C-2)/b,\ \gamma(D)=\gamma_0+\gamma_1D\).

    n b₀ b₁ y* C* η γ₀ δ γ₁ A β₀ β₁
    10 0.4533 0.455 0.03506 2.526 0.2704 0.3881 0.11073 -0.03152 0.177 0.181 1.828
    10 0.455 0.47 0.03548 2.522 0.2705 0.39691 0.11315 -0.03186 0.179 0.182 1.823
    10 0.47 0.49 0.03946 2.484 0.2755 0.41018 0.12368 -0.0337 0.167 0.191 1.734
    10 0.49 0.5 0.0456 2.43 0.28103 0.42925 0.14357 -0.03779 0.146 0.205 1.615
    10 0.5 0.52 0.0491 2.401 0.2845 0.44806 0.1577 -0.04007 0.14 0.212 1.562
    10 0.52 0.58 0.05709 2.343 0.2915 0.4976 0.18811 -0.04387 0.13 0.226 1.47
    11 0.4478 0.455 0.03565 2.479 0.2615 0.40838 0.11815 -0.03055 0.168 0.182 1.815
    11 0.455 0.47 0.03762 2.458 0.2635 0.41917 0.12491 -0.0317 0.163 0.187 1.77
    11 0.47 0.49 0.04215 2.415 0.2685 0.43931 0.14286 -0.03481 0.15 0.197 1.679
    11 0.49 0.5 0.04923 2.353 0.2745 0.4631 0.16919 -0.03935 0.127 0.213 1.554
    11 0.5 0.52 0.05329 2.322 0.2775 0.48291 0.18371 -0.04125 0.118 0.221 1.5
    11 0.52 0.578 0.06247 2.261 0.2835 0.5468 0.22847 -0.04618 0.105 0.236 1.406
    12 0.4431 0.455 0.03643 2.43 0.2535 0.43058 0.12884 -0.03049 0.159 0.184 1.795
    12 0.455 0.47 0.04004 2.393 0.2575 0.44243 0.13974 -0.03214 0.146 0.193 1.717
    12 0.47 0.49 0.04521 2.344 0.2625 0.46917 0.1652 -0.03613 0.131 0.204 1.621
    12 0.49 0.5 0.05329 2.278 0.2685 0.49418 0.19322 -0.0401 0.105 0.222 1.495
    12 0.5 0.52 0.05783 2.247 0.2715 0.52404 0.2185 -0.04292 0.096 0.23 1.441
    12 0.52 0.555 0.06759 2.193 0.2825 0.44643 0.13387 -0.02803 0.071 0.247 1.344
    13 0.4389 0.455 0.03736 2.382 0.2475 0.44692 0.13721 -0.02982 0.148 0.187 1.774
    13 0.455 0.47 0.04277 2.327 0.2525 0.47151 0.16319 -0.03388 0.128 0.199 1.662
    13 0.47 0.49 0.04858 2.275 0.2575 0.49401 0.18432 -0.03648 0.11 0.212 1.565
    13 0.49 0.5 0.05743 2.211 0.2635 0.53611 0.23084 -0.04176 0.083 0.23 1.441
    13 0.5 0.52 0.06212 2.184 0.2695 0.47448 0.16458 -0.03182 0.071 0.238 1.391
    13 0.52 0.535 0.07118 2.15 0.2815 0.32445 0 0 0.031 0.255 1.302
    14 0.4352 0.455 0.03845 2.334 0.2415 0.46941 0.15216 -0.03047 0.136 0.189 1.75
    14 0.455 0.47 0.04573 2.262 0.2485 0.49661 0.18469 -0.03473 0.109 0.206 1.608
    14 0.47 0.49 0.05205 2.211 0.2525 0.53095 0.21696 -0.0383 0.09 0.219 1.512
    14 0.49 0.5 0.06096 2.159 0.2635 0.94783 0.0638 -1.74585 0.056 0.237 1.398
    14 0.5 0.517 0.06522 2.143 0.2695 1.19149 0 -3 0.035 0.245 1.356
    15 0.455 0.47 0.04873 2.203 0.2445 0.52085 0.20522 -0.03517 0.088 0.213 1.558
    15 0.47 0.49 0.05514 2.16 0.2515 0.49682 0.17905 -0.0307 0.065 0.226 1.47
    15 0.49 0.5 0.06318 2.129 0.2615 1.12869 0 -3 0.025 0.241 1.374

Verification. The R71 quartic with \(d=n-1\) is
\[
 (2+y-ndy^2)^2-(3-2dy)^2(y^2+4y(1-y)/b_0^2).
\]
In \(y=y_*-s\) every power coefficient exceeds .00018. Therefore \(\lambda_{\min}M>y_*\); also, for \(a(y)=y^2/(1+2y)\), \(2/[1-da(y_*)-a(1-dy_*)]< C_*\) in each row. For the joint covariance bound now use S80 exactly. Writing \(z=\beta,\ J=1-b_1z+z^2,\ d_-=1+3z^2-(b_1+2/b_0)z,\ d_+=(C_*-2)z/b_0\), the quadratic \(d_--d_+\) has its vertex in \((\beta_0,\beta_1)\) and exceeds .0033 at both endpoints. For \(D'=d_-\) or \(d_+\), \(Y=\gamma_0z+\gamma_1D'\), the degree-16 Bernstein coefficients of
\[
 (Az+\delta D'-Y)J^2-nz(z-\eta J)^2+nYz^2J-n\delta z^4J
\]
on the S81 pieces of \([\beta_0,\beta_1]\) exceed .000012 for both choices in all rows. Here the interior division points are exactly the members of \(.24,.26,.28,.32,.4,.55,.65,.70,.75,.80,.85,.90,1\) inside the row interval. These direct rational signs prove (80.3), hence the price. No simultaneous diagonalization is used.
