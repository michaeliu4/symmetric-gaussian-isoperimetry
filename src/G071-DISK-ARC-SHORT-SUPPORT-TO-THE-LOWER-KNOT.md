# G071. Short support on the disk arc through the lower knot

The [normal-angle method G070](G070-SUPERHARMONIC-NORMAL-SHORT-SUPPORT.md) yields the following thresholds under the weaker mass assumption \(m\ge\tau_{23}\) on the same branch \(P\le j_2(m),\ 0<b\le b_2(m)\). In each row assume \(.60\le b\le b_1\); if the body lies in the centered ball of radius 7.4, every support radius exceeds the indicated \(R\), in **any rank**. As before, a mirror axis needs no circumradius bound. Only smooth compact convex central symmetry and stationarity \(H=u-b\) are needed beyond these hypotheses.

Use G70 verbatim with the following explicit data. The columns are \(b_1,\ R,\) a strict lower bound for all three triangle-coefficient columns together and for \(h/(t^3(1-x))\), then \(10^6 A_i\) and \(10^6 H_j\). The pressure tests here are \(b=b_1,\ p=.78923\) except in the last row, where both \((.748,.78923)\) and \((.77,.77124)\) are tested. In fact \(p\le r_2(\tau_{23})(1-\tau_{23})/\tau_{23}<.78923\) by the knot bound \(.6462137<\tau_{23}<.6462138\), or by monotonicity and the rigorously bounded radius in [S076](S076-ALL-RANKS-AT-LEAST-EIGHT-DISK-CONTACTS.md). The extra test uses \(p_0(.748)<.78913\) and convexity as in G70. The worst series ratio \(1.675^2/19\) is still below \(1/6\).

~~~text
0.7  1.675  0.00089  410220 194612 196643 1579065 -5818623 8953945 -9999108 6960621 -1993464  |  892 -892 36308 445509 -855207
0.704  1.65  0.00086  391860 260896 -849876 7218701 -22558801 38469476 -40499861 23941141 -5926247  |  868 -868 0 515550 -887209
0.708  1.625  0.00076  377807 243616 -627657 6081152 -19546528 33321990 -35268268 21099394 -5263878  |  767 -767 42945 428472 -847951
0.712  1.6  0.00064  367517 160515 398405 543296 -4379648 8254305 -9999356 7085798 -2024348  |  644 -644 137256 93697 -483806
0.715  1.58  0.00131  357196 148849 414581 480028 -4310782 8213631 -9998681 7102662 -2023110  |  1319 -1319 143606 73127 -466176
0.72  1.55  0.00191  337274 480225 -2285882 9368519 -21506438 30906806 -30404381 17797077 -4346383  |  1917 134532 -504766 1260626 -1443022
0.725  1.525  0.00092  325067 441382 -1873544 7421830 -16946121 24291178 -24268411 14560239 -3627219  |  928 133252 -440999 1062425 -1234428
0.73  1.5  0.00033  310336 649898 -3069655 9851483 -18958223 24098342 -22736359 13458637 -3308111  |  339 233183 -805529 1615102 -1643759
0.735  1.473  0.0007  311459 547082 -2375242 6484464 -10355739 10784256 -9999295 6672880 -1798388  |  10595 219100 -750414 1417272 -1412809
0.74  1.45  0.00027  288972 821392 -4141268 11488915 -18871429 21432208 -19861300 12077013 -2992028  |  279 350472 -1253561 2275508 -2090413
0.745  1.425  0.00084  277083 897333 -4526479 11888851 -18367210 19752449 -18017049 11056220 -2744621  |  853 388784 -1378943 2420719 -2161072
0.77  1.41  0.00102  267917 1022229 -5206144 12960261 -18285542 17630253 -15437642 9670322 -2424610  |  1031 449331 -1608374 2768149 -2407948
~~~

For (70.2) use the same one-variable expansions and degrees, replacing the three lower coefficients by \(1,.80,.94\), and the three upper coefficients by \(.025,.176,.26\), respectively. These suffice for monotonicity of \(B\) in \(b\) on the positive sector. On the other sector \(s\ge0,z<0\), a useful geometric cancellation is
\[
 H\le u\le |x|\sqrt{1-z^2},\qquad q f'(z)\le H^2/\sqrt{1-z^2}\le |x|^2<55.
\]
Consequently
\[
 B-h D f \ \ge\ .94t^2+.80z^2+
 \left[.60(1.41)-1.34\{\,.26+.176(1.675+.77)\,\}-.025(55)\right]t|z|>0.
\]
This again contradicts (70.1). The argument does not require a free dimension, stability, or equality with the disk perimeter. The stated volume, pressure, and support apertures still apply.

Independent replay: all thirteen endpoint pressure/mass pairs, including the upper chord on the last row, all thirty-nine triangle sign groups, and the one-variable estimates were reproduced in exact rational arithmetic. The common negative-sector bound follows from the curved normal-angle estimate and the radius bound; no enumeration of bodies is used.
