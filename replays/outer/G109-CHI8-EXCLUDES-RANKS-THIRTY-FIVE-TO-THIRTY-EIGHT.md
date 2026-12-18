# G109. Eighth-branch upper mid-ranks

Under G107's contact assumptions, including the lower-knot nonround case with free-line stability, **ranks 35–38 are excluded**. Use G108's identical test and table conventions, with

    n     pressure boundaries                          R
    35    .29649 .30 .305 .31 .32 .33334              40.1
    36    .29563 .30 .305 .31 .32 .32880              40.8
    37    .29480 .30 .305 .31 .32 .32445              41.5
    38    .29401 .30 .31 .32 .32026                   42.1

Here \(R\) is from R121, and \(h,C_*\) are taken exactly as in G108 (e.g. .305 upper uses .31, .305 lower uses .30). In G108's sensitivity check the six absolute power and derivative sums are bounded by \((634,1.90,.28,6.50,.064,.036)\). All remaining bounds are met except \( \theta \), the 50th entry, which can reach 4 instead of 3. Since it enters the angular part linearly, we can multiply the derivative budget by 2; \(2\cdot10^{-17}\cdot4\cdot10^{10}<10^{-6}\), so the same subtraction suffices.

Companions geometry-G109.py and .out: the 19 exact scalar checks give spectral sign above \(1.78\cdot10^{-6}\), feasibility margin above \(9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular sign above \(10^{-5}\), depth at most five. Therefore the same integrated contradiction applies throughout. This finite verification does not give a dimension-independent geometric exclusion.

**Independent replay.** The coordinator matched all 19 pressure endpoints and support/curvature choices with R121–123a, and confirmed the widened coefficient/derivative bands and theta exception. The exact rational witness outputs were reproduced bit for bit for all 19, using independent rank-split processes for the last two ranks. This does not verify any complete rank in the residual 21–34 window.
