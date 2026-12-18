# R113a–115. Refined support and retained exterior-hazard prices for the rank-six phase

## R113a. Rank 29 supplement

    29 .3405 .02822 2.110
    29 .3500 .03086 2.083
    29 .3550 .03215 2.074
    29 .3600 .03335 2.069
    29 .3650 .03444 2.067

Both R113 margins persist (coefficient minimum greater than .000073, C slack greater than .000021).

## R114. Upper-pressure lifting of χ₆ short supports in ranks 7–8

Use R111–112 with n=7 or 8, \(m\in[\tau_{67},\tau_{56}],\ P=j_6(m),\ b\le b_6(m)\), on the pressure strips below. Use G097's mass and pressure bounds on this arc, in particular \(b_6\le.44930,\ r_6\le 2.472\) and \(p=P/m\le.942224\). Since
\[
 -dp/db_6=p(p+b_6)/(1+5/r_6^2)<.73,
\]
and \(p(\tau_{56})<.92265\), we have \(p<.92265+.73(.44930-b)\). In the following rows use columns \(b_-,b_+,R,p_+,10^{10}(A_1,\ldots,A_{10},H_1,\ldots,H_5)\). Under \(b_-\le b\le b_+\), one has \(u>R\).

    0.43 0.44 2.004 0.93674 7024131765 5461006382 -6686987402 38411654897 122314237686 -840849294142 1848321772206 -2126659088142 1279674202261 -316982638034 1954 525447534 -7625365465 34210089195 -40640682409
    0.44 0.45 1.96 0.92944 6586824889 4564263710 750002548 -3157940362 236376190750 -1058819727969 2170183005469 -2447269668560 1458015334596 -359048633183 19366 206972515 -3790270346 21355739244 -24314293089

Indeed use R112's polynomial with these two b endpoints and \(p_+\) on the positive sign, replacing q there by .27 since \(u>1.86\) by R112, \((1.86-.45)^2/7>.27\). On the adverse sign take \(q=200(1-z^2)\) since \(L\le14.5\) by R111 and \(H\le(L-b)\sqrt{1-z^2}\) there. The normalized Bernstein coefficients for h exceed \(10^{-7}\); across both triangles and signs the main coefficients exceed .00195 and .01936 respectively in the two rows.

## R115. Curvature price near an exterior-hazard anchor

Let \(C=3-Eq\), assume R111's hypotheses, and **add** \(P/(1-m)\ge 1.305\) (as at the proposed χ₆ contacts by G097). The following entries in columns .37, .38, ... , .45 bound C from above whenever b is at most the column pressure. A dash marks no entry. Each can be combined by minimum with R113.

    n  .37    .38    .39    .40    .41    .42    .43    .44    .45
    7   -      -      -      -      -    2.191  2.228  2.265  2.301
    8   -      -      -      -    2.173  2.210  2.247  2.283  2.320
    9   -      -      -    2.152  2.189  2.226  2.262  2.299  2.335
    10   -      -    2.129  2.166  2.203  2.239  2.276  2.312  2.348
    11   -      -    2.141  2.178  2.215  2.251  2.287  2.323  2.359
    12   -    2.115  2.152  2.189  2.225  2.261  2.297  2.333  2.368
    13   -    2.125  2.162  2.198  2.235  2.271  2.306  2.342  2.377
    14   -    2.134  2.170  2.207  2.243  2.279  2.314  2.350  2.385
    15 2.105  2.142  2.178  2.214  2.250  2.286  2.322  2.357  2.392
    16 2.112  2.149  2.185  2.221  2.257  2.293  2.328  2.363  2.398

As in R109, write \(r>0\) for the solution of \(r-d/r=b,\ d=n-1\); \(Q_*=d/r^2,\ Q=Eq\). For any \(\hat r\ge r\), the retained S10 monotonicity and Jensen gives
\[
 (Q_*-Q) \int_0^\infty e^{-\hat r t-t^2/2}\frac{t^2}{2}
 (1+t/\hat r)^{d-6} G(t/\hat r)\,dt
 \le\frac{1}{1.305}-\int_0^\infty e^{-\hat r t-t^2/2}(1+t/\hat r)^d\,dt ,
\quad
 G(x)=1+14x/3+25x^2/3+184x^3/27+2.2x^4.
\]
Here \((1+x)^6/(1+2x/3)^2\ge G(x)\) for \(x\ge0\) by expanding the difference after clearing the denominator. In every entry take \(\hat r\) to be the radius at the column pressure rounded **up** to the next \(10^{-7}\). The first integral exceeds .109. Subtract \(d/\hat r^2\) from 3 and add the right-hand side divided by .109; this gives a number below the displayed bound by at least .000001. To check these scalar signs expand the two polynomials in t and integrate by R109's Mills recurrence, using terms through index 219 in the two exponential series in \(J_0\) and twice the first omitted term, and
\[
 \sqrt{\pi/2}=1.253314137315500251207882642405522626503493370304969158314961788171146827303920987473297919\ldots .
\]
The last decimal interval can equivalently be obtained by the Machin formula. No spectral interpolation, directional moment or rank-shape assumption besides the stated compact contact hypotheses is needed.

**Independent exact checks:** [five rank-29 quartics](R113a-chi6-caps-replay.out), [two sharpened support rows](R114-chi6-sharp-support-replay.out), and [71 retained exterior-hazard covariance entries](R115-chi6-hazard-caps-replay.out) rerun by the coordinator. The retained hazard is an explicit hypothesis on compact convex contacts, not a generic stability estimate without that hypothesis.

