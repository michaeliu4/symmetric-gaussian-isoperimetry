# S106. Rank-ten through rank-twelve obstructions on the rank-six arc

Within G097's sharp-contact hypotheses, exactly as in S90, no effective core of rank \(10,11,12\) occurs. This uses neither arbitrary fixed-dimensional convexity nor classification of all minimizers.

Repeat [S105](S105-CHI6-RANKS-EIGHT-NINE-CONTACT-EXCLUSION.md), with \(e=.23,\ \zeta=.4,\ z=3.65,\ \mu=.35,\ \lambda=7\), the same signed pressure price, the same corner penalties (including \(3u(\omega_1-\omega_0)^2/16\)), and the following replacements. For \(n=10,11,12\) use R111 upper radii \(16.7,17.7,18.7\) and the spectral parameters \((U_c,U_*,D_0)=(2.9,3.24,.30),(3.0,3.40,.29),(3.2,3.56,.28)\), respectively. In each case \(D_0U_*\le1\) and \(U_*^2\ge n-1+.44930 U_*\). As before \(P/(1-m)\ge1.305\). Round the pressure right endpoint up to the next hundredth and use R112 for h, R115 for \(C_*\):

    upper pressure    .38    .39    .40    .41    .42    .43    .44    .45
    h                 2.40   2.32   2.24   2.16   2.08   2.00   1.92   1.86
    C* rank 10         -     2.129  2.166  2.203  2.239  2.276  2.312  2.348
    C* rank 11         -     2.141  2.178  2.215  2.251  2.287  2.323  2.359
    C* rank 12        2.115  2.152  2.189  2.225  2.261  2.297  2.333  2.368

The exact closed pressure boundaries are:

    10    .388       .39 .40 .405 .41 .415 .42 .425 .43 .44 .44930
    11    .3827      .39 .40      .41      .42 .425 .43 .44 .44930
    12    .3781  .38 .39 .40 .405 .41 .415 .42 .425 .43 .44 .44930

Use the S105 checker with the new ROWS literal in the [exact replay](S106-chi6-ranks-10-12-replay.py). On \(1.86\le r\le18.7\) one has \(|s|<2.51,\ |s'|<1,\ |rs'|<2.13\). The maximum sums of absolute powers with \(|s|=2.51\), for the polynomial part of \(\phi\), \(\Psi\), \(\psi\), and their respective s derivatives, are bounded by the pairs \((5.46,8.16),(.097,.106),(.0106,.0094)\). Thus \(|\phi|<10, |r\phi'|<80, |\Psi|<.1,|\Psi'|<.2,|\psi|<.011,|\psi'|<.02\). S88's perturbation bounds \(|a|<2000,\ |c|<10,\ J_3<5100\), Taylor data errors \(10^{-17}\) and joint sensitivity \(10^9\) still hold, with \( .75\le\theta<1.59\). These bounds refer to V69's two residual coefficients \(a,c\), not to mass and pressure constants. The S90 reserve therefore suffices.

All 29 rows pass the author's exact replay (four batches reordered to match ROWS, with spectral checks first in S91.out). The spectral and feasibility margins exceed \(3.35\cdot10^{-7},4.99\cdot10^{-7}\), respectively; normalized \(v\) and support coefficients exceed \(1.909\cdot10^{-5},1.001\cdot10^{-5}\), respectively, with at most seven halvings. Thus V69's integrated inequality gives strict contradiction. This is an arithmetic-assisted auxiliary exclusion, not a noncomputational proof of the general conjecture.

**Independent check.** The coordinator's complete replay agrees with the author's [exact output](S106-chi6-ranks-10-12-replay.out), and the [retained exterior-hazard coefficients](R114-115-CHI6-SHARP-SUPPORT-AND-HAZARD-PRICES.md) passed their separate exact comparison.
