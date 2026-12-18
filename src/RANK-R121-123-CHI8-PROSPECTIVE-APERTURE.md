# R121–123. Prospective eighth-branch support and curvature bounds

This packet depends on the last-contact setup of G097/G101, applied conditionally starting at the seven/eight knot. It **does not** establish the seventh or eighth phase, or any unrestricted higher-dimensional minimizer classification. The geometric target here is solely the numerical aperture forced at a hypothetical smooth compact centrally symmetric convex ordinary even volume-stable core, with \(H=u-b,\ P=j_8(m),\ \tau_{89}\le m\le\tau_{78},\ 0<b\le b_8(m)\). At a last contact the earlier R27, S53, S59 and strict exterior comparisons apply. Treat rank eight itself by the same endpoint and local-stability argument as G101, not by these rows.

### R121. Endpoints, lower pressures and circumradii

For the lower anchor take
\[
 R_0=3.011659596728689179279355859120997148643030481633119034475603,\quad
 r_0=2.8332103077355073351686317150410117325178939791436433200279551939346776226.
\]
At \(Y_i=R_0+i10^{-60},\ i=0,1\), the radius \(F_8^{-1}(F_9(Y_i))\) belongs to \(r_0+i10^{-60}\pm10^{-66}\) (opposite CDF inequalities by \(>5.51\,10^{-67}\)). The signs of \(\rho_9(Y_i)-\rho_8\) at both sides of those brackets are negative and positive respectively: the intervals are \((-3.374,-3.372)10^{-63},\ (5.97,5.98)10^{-64}\). This independently reproduces V77's endpoints by the ordinary alternating exponential series through indices 139 and 140 (integrate termwise for the CDF), and \(\sqrt{2/\pi}\) to 80 decimal places, e.g. from the arctangent series for Machin's identity. Adjacent single crossing gives
\[
 \tau_{89}=.56917072221852764\ldots,\quad j_8(\tau_{89})=.55163528688645724\ldots,\quad
 b_9(\tau_{89})>.35531689,\quad .3625147928<b_8(\tau_{89})<.3625147929.
\]
At the upper anchor G101/V74 give \(\tau_{78}=.57429374095852379\ldots,\ j_8=.54973357798256343\ldots,\ b_8<.37991\). Thus throughout the indicated interval \(7<r_8^2<9,\ .95723<p=P/m<.96920,\ P/(1-m)>1.2804034\), by monotonicity of the hazard and the decreasing \(p\) on this pressure-bearing branch. In particular the upper pressure may be enlarged to .38.

Write \(d=n-1,\ R_n(c)=(c+\sqrt{c^2+4d})/2\), \(A_n(c)=\rho_n(R_n(c))/(1-F_n(R_n(c)))\). S59 requires this last ratio at \(c=b\) to dominate the candidate hazard. The R27 pressure cap gives \(b\le 2/\sqrt{n+1}\). S53's decreasing edge hazard is already \(<1.279271\) at \(n=48\); hence the only higher ranks needing consideration are 9–47. Each following row gives \(n,b_0,L_0\). Since \(A_n(b_0)<1.2804034\) we have \(b>b_0\), and the circumradius obeys \(L<L_0\).

    9 0.35531 17.3
    10 0.34923 18.5
    11 0.344 19.7
    12 0.33943 20.8
    13 0.3354 21.9
    14 0.33181 22.9
    15 0.32858 23.9
    16 0.32565 24.9
    17 0.32299 25.9
    18 0.32054 26.8
    19 0.31829 27.7
    20 0.31621 28.6
    21 0.31427 29.5
    22 0.31247 30.3
    23 0.31078 31.2
    24 0.3092 32
    25 0.30771 32.8
    26 0.30631 33.6
    27 0.30499 34.4
    28 0.30373 35.1
    29 0.30254 35.9
    30 0.30141 36.6
    31 0.30033 37.3
    32 0.29931 38
    33 0.29832 38.7
    34 0.29739 39.4
    35 0.29649 40.1
    36 0.29563 40.8
    37 0.2948 41.5
    38 0.29401 42.1
    39 0.29324 42.8
    40 0.29251 43.4
    41 0.2918 44.1
    42 0.29111 44.7
    43 0.29045 45.3
    44 0.28981 45.9
    45 0.28919 46.5
    46 0.2886 47.1
    47 0.28802 47.7

To verify the exterior pressures use the integrated polynomial rule in R123: \(I_n(R_n(b_0))>1/1.2804034+4.9\,10^{-8}\) in all rows even after rounding the radius upward. For the cap test at \(n=48\) one may take \(R=7\) exactly. For circumradii use R117's quartic rule at the stated \(b_0,L_0\): \(y=z^2/L_0^2,\ I=1+2y,\ B=3-(z-b_0)^2/d\). Each degree-12 Bernstein ordinate of \(b_0^2 I(I-By)-y(1-y)B^2\) on \([i/4,(i+1)/4]\) for \(1\le i<4\sqrt{n+1}\) exceeds .000126. Also \(L_0>3\sqrt3,\ (n+1)/L_0^2<.08\). The directional covariance obstruction R94 applies.

### R122. Short supports

For \(L\le48,\ .288\le b\le b_+,\ .95723\le p\le.96920\), the support u exceeds h in each row \(b_+,h,10^{10}(A_1,\ldots,A_{10},H_1,\ldots,H_5)\), in R104 notation.

    0.29 2.78 15188102311 23942944122 22335759172 -7432283327 158390835008 -706722997557 1788119602645 -2500000000000 1817578164888 -540137202103 32189 227495846 -2923755739 11388044631 -11219234808
    0.3 2.7 14215815406 21100515658 18013177632 -14355424152 182022012157 -763843884752 1846012873964 -2500000000000 1767711412428 -512069615793 26472 55588645 -445111433 -83054041 6013643425
    0.31 2.62 13284422138 18181171259 17912155365 -37508306503 253212111258 -896166691949 1958432709824 -2500000000000 1698773374973 -477186949567 21981 -21981 394179029 -3834286919 11008345248
    0.32 2.54 12385850128 15576296143 17385051178 -54422577168 316246390019 -1033910089817 2087733572691 -2500000000000 1616513588210 -436576094712 18062 -18062 257845992 -2723289018 8467934098
    0.33 2.46 11507817170 13442857067 14843341637 -55457029180 318839750473 -1045576355409 2103097495505 -2500000000000 1600090504030 -426531465056 396250 -21728437 575969062 -4065305441 9946894272
    0.34 2.36 10422541836 11005098563 14145669822 -70521558858 380633757331 -1181682554124 2230946276170 -2500000000000 1521075187412 -388483460008 338039 -18090796 479324434 -3383168229 8277856896
    0.35 2.3 9858344307 9560872668 15003385705 -82506977028 410999321643 -1222871519890 2257559128173 -2500000000000 1510191786009 -383666524151 6182282 -168944556 1719778459 -7317250836 12969298329
    0.36 2.22 9074718522 8066840356 14072023154 -90059229479 450301897490 -1313057785964 2340955825622 -2500000000000 1462260645931 -361240104654 1043485 -42087586 672817615 -3774179952 8029124904
    0.37 2.13 8228988397 6432690137 15317512968 -106214050835 503766558566 -1409994470483 2422283168820 -2500000000000 1417194582589 -340238053340 4073322 -111742539 1149029243 -4993841943 9062653210
    0.38 2.05 7528353405 4981078458 17909207309 -123384697524 548848311678 -1477583372780 2472149236465 -2500000000000 1392934206897 -329294311399 10519398 -227046383 1837578226 -6664264230 10599588992

R104's signed adjoint identity and its two-triangle coefficient check apply as in R118: use the stated pressure and p endpoints, the adverse bound \(q\le2304(1-z^2)\), lower zero on the favorable side, and \(2.78^2/23<3/8\) for the 1.6 series-tail factor. Degree-14 Bernstein coefficients for the auxiliary function divided by \(t^3(1-t^2)\) exceed \(10^{-6}\) on the intervals of width .05 in \(t^2\). The two-triangle signed coefficients exceed .011, after division by \(t^2\) or \(z^2\), using widths .05 on the degree-14 axis and breakpoints \(0,.5,.78,.90,.96,1\) on the degree-9 or 24 axis, for both signs and both pressure endpoints.

### R123. Exterior curvature caps

In each nonempty entry \(3-Eq<C_*\) when b is no greater than the indicated column heading. Here \(P/(1-m)\ge1.2804034\) is essential. In particular rank nine uses \(L<17.3\); for \(b\le.37\) take \(h=2.13,\ C_*=2.170\), and above this take \(h=2.05,\ C_*=2.204\). Thus \(b+(3-Eq)/b<6.478\) in rank nine, by separate bounds on both summands in each strip.

    n    .29   .30   .31   .32   .33   .34   .35   .36   .37   .38
     9    -     -     -     -     -     -     -   2.135 2.170 2.204
    10    -     -     -     -     -     -   2.113 2.148 2.183 2.217
    11    -     -     -     -     -     -   2.124 2.159 2.194 2.228
    12    -     -     -     -     -   2.100 2.134 2.169 2.203 2.237
    13    -     -     -     -     -   2.109 2.143 2.178 2.212 2.246
    14    -     -     -     -     -   2.117 2.151 2.186 2.220 2.253
    15    -     -     -     -   2.089 2.124 2.158 2.193 2.226 2.260
    16    -     -     -     -   2.096 2.131 2.165 2.199 2.233 2.266
    17    -     -     -     -   2.102 2.137 2.171 2.205 2.239 2.272
    18    -     -     -     -   2.108 2.142 2.176 2.210 2.244 2.277
    19    -     -     -   2.079 2.113 2.147 2.181 2.215 2.249 2.282
    20    -     -     -   2.084 2.118 2.152 2.186 2.220 2.253 2.286
    21    -     -     -   2.088 2.122 2.157 2.190 2.224 2.257 2.291
    22    -     -     -   2.092 2.127 2.161 2.195 2.228 2.261 2.294
    23    -     -     -   2.096 2.131 2.165 2.198 2.232 2.265 2.298
    24    -     -   2.066 2.100 2.134 2.168 2.202 2.235 2.269 2.301
    25    -     -   2.069 2.104 2.138 2.172 2.205 2.239 2.272 2.305
    26    -     -   2.073 2.107 2.141 2.175 2.208 2.242 2.275 2.308
    27    -     -   2.076 2.110 2.144 2.178 2.211 2.245 2.278 2.311
    28    -     -   2.079 2.113 2.147 2.181 2.214 2.248 2.281 2.313
    29    -     -   2.082 2.116 2.150 2.184 2.217 2.250 2.283   -  
    30    -     -   2.084 2.119 2.153 2.186 2.220 2.253   -     -  
    31    -     -   2.087 2.121 2.155 2.189 2.222 2.255   -     -  
    32    -   2.055 2.090 2.124 2.157 2.191 2.224   -     -     -  
    33    -   2.058 2.092 2.126 2.160 2.193 2.227   -     -     -  
    34    -   2.060 2.094 2.128 2.162 2.195   -     -     -     -  
    35    -   2.062 2.096 2.130 2.164 2.198   -     -     -     -  
    36    -   2.064 2.098 2.132 2.166   -     -     -     -     -  
    37    -   2.066 2.100 2.134 2.168   -     -     -     -     -  
    38    -   2.068 2.102 2.136 2.170   -     -     -     -     -  
    39    -   2.070 2.104 2.138   -     -     -     -     -     -  
    40    -   2.072 2.106 2.140   -     -     -     -     -     -  
    41    -   2.074 2.108   -     -     -     -     -     -     -  
    42    -   2.075 2.109   -     -     -     -     -     -     -  
    43    -   2.077 2.111   -     -     -     -     -     -     -  
    44  2.044 2.079   -     -     -     -     -     -     -     -  
    45  2.046 2.080   -     -     -     -     -     -     -     -  
    46  2.047 2.082   -     -     -     -     -     -     -     -  
    47  2.049   -     -     -     -     -     -     -     -     -  

Exact rule as in R115 and R119. Round up the radius at the column pressure to the nearest \(10^{-7}\) grid point r. Integrate against \(e^{-rt-t^2/2}\,dt\) on \(t\ge0\):
\[
 I_n(r)=\int(1+t/r)^d,\qquad
 Q_n(r)=\int(1+t/r)^{d-6}t^2(135+630s+1125s^2+920s^3+297s^4)/270,\quad s=t/r.
\]
Here \(I_n(r)\) denotes the reciprocal hazard. R115 gives \(C\le3-d/r^2+(1/1.2804034-I_n(r))/Q_n(r)\). In all 197 entries \(Q_n(r)>.12106\) and the parenthesized gap is positive. Even using the smaller divisor .120, the expression lies below the table entry by more than .000004. For an exact replay expand both polynomials, use the Mills recurrence \(J_1=1-rJ_0,\ J_{i+2}=(i+1)J_i-rJ_{i+1}\), and
\[
 J_0=e^{r^2/2}\left(\sqrt{\pi/2}-r\sum_{i\ge0}(-r^2/2)^i/(i!(2i+1))\right).
\]
Take both series through index 359 with twice the first omitted absolute term, and Machin arctangents through index 149 or equivalent enclosures of \(\pi\) to 150 decimal places. The separate R121 floors use exactly the same integrals.


### R123a. Complementary lower-pressure estimates

As in R119a each row \(n,b_0,y_*,C_*\) guarantees \(\lambda_{\min}(M)>y_*,\ 3-Eq<C_*\) whenever \(b\ge b_0\), by R96. The five coefficients of R113's translated quartic exceed .000073 and the scalar curvature estimate has residual slack exceeding .000029. Take the minimum with R123 whenever both apply; the different pressure-order assumptions are essential.

    14 0.33181 0.01632 2.647
    14 0.34 0.01745 2.627
    14 0.35 0.01893 2.602
    14 0.36 0.02053 2.575
    14 0.37 0.02227 2.547
    15 0.32858 0.01628 2.625
    15 0.33 0.01648 2.621
    15 0.34 0.01792 2.594
    15 0.35 0.01949 2.566
    15 0.36 0.0212 2.537
    15 0.37 0.02307 2.506
    16 0.32565 0.01628 2.602
    16 0.33 0.0169 2.59
    16 0.34 0.01843 2.561
    16 0.35 0.0201 2.53
    16 0.36 0.02193 2.498
    16 0.37 0.02394 2.464
    17 0.32299 0.0163 2.58
    17 0.33 0.01735 2.558
    17 0.34 0.01897 2.527
    17 0.35 0.02075 2.493
    17 0.36 0.02271 2.458
    17 0.37 0.02488 2.421
    18 0.32054 0.01635 2.557
    18 0.33 0.01783 2.526
    18 0.34 0.01955 2.492
    18 0.35 0.02145 2.455
    18 0.36 0.02356 2.417
    18 0.37 0.0259 2.378
    19 0.31829 0.01642 2.534
    19 0.32 0.01668 2.529
    19 0.33 0.01834 2.493
    19 0.34 0.02017 2.456
    19 0.35 0.0222 2.417
    19 0.36 0.02446 2.376
    19 0.37 0.027 2.333
    20 0.31621 0.01651 2.512
    20 0.32 0.01713 2.498
    20 0.33 0.01888 2.46
    20 0.34 0.02083 2.42
    20 0.35 0.023 2.378
    20 0.36 0.02544 2.334
    20 0.37 0.02817 2.289
    21 0.31427 0.01662 2.489
    21 0.32 0.0176 2.466
    21 0.33 0.01945 2.426
    21 0.34 0.02153 2.383
    21 0.35 0.02386 2.338
    21 0.36 0.02648 2.292
    21 0.37 0.02939 2.246
    22 0.31247 0.01675 2.466
    22 0.32 0.0181 2.434
    22 0.33 0.02007 2.391
    22 0.34 0.02228 2.346
    22 0.35 0.02477 2.299
    22 0.36 0.02756 2.251
    22 0.37 0.03064 2.205
    23 0.31078 0.0169 2.442
    23 0.32 0.01862 2.402
    23 0.33 0.02072 2.356
    23 0.34 0.02308 2.308
    23 0.35 0.02573 2.26
    23 0.36 0.02868 2.212
    23 0.37 0.03187 2.167
    24 0.3092 0.01707 2.419
    24 0.31 0.01722 2.415
    24 0.32 0.01918 2.369
    24 0.33 0.02141 2.321
    24 0.34 0.02391 2.271
    24 0.35 0.02672 2.221
    24 0.36 0.02978 2.175
    24 0.37 0.03299 2.134
    25 0.30771 0.01725 2.396
    25 0.31 0.01769 2.385
    25 0.32 0.01977 2.336
    25 0.33 0.02213 2.285
    25 0.34 0.02478 2.235
    25 0.35 0.0277 2.186
    25 0.36 0.03082 2.142
    25 0.37 0.03395 2.108
    26 0.30631 0.01745 2.372
    26 0.31 0.01819 2.354
    26 0.32 0.0204 2.303
    26 0.33 0.02288 2.251
    26 0.34 0.02566 2.2
    26 0.35 0.02866 2.153
    26 0.36 0.03173 2.114
    26 0.37 0.03468 2.088
    27 0.30499 0.01767 2.349
    27 0.31 0.01872 2.323
    27 0.32 0.02104 2.27
    27 0.33 0.02365 2.217
    27 0.34 0.02652 2.167
    27 0.35 0.02953 2.124
    27 0.36 0.03248 2.093
    27 0.37 0.03516 2.076
    28 0.30373 0.01789 2.325
    28 0.31 0.01927 2.292
    28 0.32 0.02171 2.237
    28 0.33 0.02443 2.185
    28 0.34 0.02734 2.138
    28 0.35 0.03027 2.101
    28 0.36 0.03301 2.078
    28 0.37 0.03541 2.07
    29 0.30254 0.01813 2.302
    29 0.31 0.01985 2.261
    29 0.32 0.02239 2.206
    29 0.33 0.02518 2.155
    29 0.34 0.02807 2.112
    29 0.35 0.03086 2.083
    29 0.36 0.03335 2.069
    30 0.30141 0.01839 2.279
    30 0.31 0.02044 2.23
    30 0.32 0.02307 2.176
    30 0.33 0.02589 2.128
    30 0.34 0.02869 2.092
    30 0.35 0.03127 2.071
    31 0.30033 0.01865 2.256
    31 0.31 0.02104 2.201
    31 0.32 0.02373 2.148
    31 0.33 0.02652 2.105
    31 0.34 0.02917 2.077
    31 0.35 0.03151 2.064
    32 0.29931 0.01892 2.233
    32 0.3 0.01909 2.229
    32 0.31 0.02163 2.173
    32 0.32 0.02435 2.123
    32 0.33 0.02704 2.087
    32 0.34 0.02951 2.066
    33 0.29832 0.0192 2.211
    33 0.3 0.01961 2.202
    33 0.31 0.02221 2.147
    33 0.32 0.0249 2.102
    33 0.33 0.02746 2.072
    33 0.34 0.0297 2.06
    34 0.29739 0.01947 2.19
    34 0.3 0.02013 2.175
    34 0.31 0.02275 2.123
    34 0.32 0.02536 2.084
    34 0.33 0.02775 2.063
    35 0.29649 0.01974 2.17
    35 0.3 0.02064 2.15
    35 0.31 0.02324 2.103
    35 0.32 0.02573 2.071
    35 0.33 0.02792 2.057
    36 0.29563 0.02001 2.15
    36 0.3 0.02112 2.127
    36 0.31 0.02367 2.085
    36 0.32 0.02601 2.061
    37 0.2948 0.02025 2.132
    37 0.3 0.02157 2.107
    37 0.31 0.02402 2.071
    37 0.32 0.02618 2.055
    38 0.29401 0.02048 2.116
    38 0.3 0.02197 2.089
    38 0.31 0.02428 2.061
    38 0.32 0.02626 2.052
    39 0.29324 0.02068 2.101
    39 0.3 0.0223 2.075
    39 0.31 0.02447 2.054
    40 0.29251 0.02086 2.087
    40 0.3 0.02257 2.064
    40 0.31 0.02458 2.05
    41 0.2918 0.021 2.076
    41 0.3 0.02278 2.055
    42 0.29111 0.02111 2.066
    42 0.3 0.02292 2.049
    43 0.29045 0.02119 2.058
    43 0.3 0.02299 2.046
    44 0.28981 0.02123 2.052
    44 0.29 0.02127 2.052
    45 0.28919 0.02124 2.047
    45 0.29 0.02138 2.046
    46 0.2886 0.02122 2.044
    46 0.29 0.02145 2.043
    47 0.28802 0.02117 2.042

**Verification.** [Consolidated exact replay](RANK-R121-123a-chi8-aperture-replay.js) and [output](RANK-R121-123a-chi8-aperture-replay.out) cover 39 pressure/circumradius rows, ten short supports, 197 exterior curvature caps and 176 complementary lower-pressure caps. The coordinator independently replayed all radius and support signs and checked the exact lower knot and the rank-nine input rows. These are hypothetical contact inputs; rank seven has not yet been completed.
