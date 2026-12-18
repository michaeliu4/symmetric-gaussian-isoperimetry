# G115. Upper-pressure portion of ranks 26–32

Assume G108's eighth-phase comparison scope, including free-line stability, also for the corresponding nonround lower-knot case. This excludes contacts in these ranks for \(b\ge.34\). Lower pressures require separate rows. Apply G108 with G109's sensitivity allowance and no change in geometry; use R121 for the radius caps, R122 for h (not R129c), and R123/R123a as in G108.

    n       pressure boundaries                       radius cap
    26      .34  .35  .36  .38                         33.6
    27      .34  .35  .37797                           34.4
    28      .34  .35  .37140                           35.1
    29      .34  .35  .36515                           35.9
    30      .34  .35922                                36.6
    31      .34  .35356                                37.3
    32      .34  .34816                                38.0

All six absolute power-sum and s derivative bounds are below \((469,1.25,.20,6.57,.060,.033)\); only \(\theta\) needs the G109 allowance. The recorded signs in geometry-G115.out were obtained by the direct Bernstein formula: spectral minimum \(>1.91\cdot10^{-6}\), feasibility slack \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018B_i(J)\), normalized angular minimum \(>10^{-5}\), depth at most four. The companion geometry-G115.py uses the identical midpoint transform G114 on precisely the same radial cells for faster replay.

**Independent replay.** The coordinator matched the rank-pressure partition and input tables, ran all 12 exact midpoint outputs bit for bit against the author's direct-transform logs, and reran one row with the direct transform as well. Lower pressures require G116.
