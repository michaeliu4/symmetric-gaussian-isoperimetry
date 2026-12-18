# R094. Short supports with improved adverse-sector curvature control

Rank R95. This is an ordinary short-pole statement only. Use [R093](R093-CHI4-AXIAL-CURVATURE-SUPPORTS-RANKS-5-22.md) for the preliminary radius bound, [R092](R092-CHI4-RANK-INDEPENDENT-SHORT-SUPPORTS.md) for the initial short support, and [S084](S084-MODERATE-PRESSURE-BALL-ARC-SUPPORT.md) for the two-triangle angular convention. The coordinator independently reproduced all seven exact angular rows, the h profile signs, and the radius-18.4 preliminary polynomial minimum .00097557510394. See [angular replay](R094-rational-adverse-support-replay.js). This result applies only up to rank 16, with the stated pressure and ratio inequalities.

## R95 (Rank). Angular curvature strengthening of S77 in ranks at most sixteen

Use the R94 hypotheses with \(5\le n\le16,\ .44\le b\le b_+,\ .845\le p=P/m\le.895753\), where m is interior mass. Then every support exceeds the tabulated R.

Indeed \(L<18.4\) follows from (94.1) at \(n=16,\ b_0=.44,\ L_0=18.4\), for which the same quarter-interval Bernstein coefficients exceed .00097. This implies the bound for all smaller ranks as well: replacing d by 15 only increases B and decreases the final polynomial on the shorter z interval. Also \(u>1.96\) by R93, since \(b\le.50\). In particular
\[
 q=|A|^2\ge H^2/d \ge 1.46^2/15>.14 .
\]
Along any axis e, write \(s=x\cdot e,\ z=\nu\cdot e\). The key observation is the improved upper curvature bound **on the adverse sector**:
\[
 sz\le0\quad\Longrightarrow\quad
 H=u-b\le L\sqrt{1-z^2}-b\le(L-b)\sqrt{1-z^2},\qquad
 q\le H^2\le324(1-z^2).
\]
The last inequality uses convexity. Thus the signed normal test of S77 is stronger in both directions. Columns below are \(b_+,R,10^{10}(A_1,\ldots,A_{10},H_1,\ldots,H_5)\).

    0.455 2.35 9951834438 13033977775 -36718172461 229243691022 -457274740573 290743311295 410317178244 -1000000000000 800137024057 -234988292456 6595 2398947679 -24925080658 83031641457 -93821150436
    0.46 2.3 9453202388 11858082976 -34161175596 206649484499 -390075923255 182543761605 492446054457 -1000000000000 760357873045 -217233253177 8848 2197755332 -22827525013 75998141922 -85751829614
    0.465 2.27 9189008656 10882924547 -27756985156 166973858534 -289444174851 45062813072 584975343013 -1000000000000 722167890064 -201309289617 3821 1864121013 -19371711351 64554350971 -73002053145
    0.47 2.24 8907195382 9649917847 -12519847126 41819104085 226368115825 -1247861352682 2642084190286 -3000000000000 1794924374529 -445166094683 417 1456949255 -14794770128 47091835764 -47403742625
    0.48 2.16 8171112667 7744352529 -7924748279 27046121991 257141571442 -1300501291553 2684789290148 -3000000000000 1771588614189 -433716881699 1258 1049983901 -12486151234 46063172273 -49772405089
    0.49 2.08 7482539978 7301385620 -20211329373 99302268119 -10473411535 -663667572162 1689224943751 -2030698866448 1246199413406 -311892790269 714 1238160996 -14102844938 50785512662 -57982282842
    0.5 2 6824229158 5825458847 -11483844361 32708664191 205532889780 -1084648531785 2228589224607 -2463571640546 1438187770672 -347794948424 1155 948128429 -10424981857 35912867495 -38467798166

For precise replication suppose a supporting radius is at most R, and take e in that direction. Set \(t=s/R,\ x_0=t^2,\ a=s(1+\sum A_i x_0^i)\), \(h=\sum_{j=1}^5 H_j(t^{2j+1}-t^{13})\). Thus the exact S77 expectation, from R93 and the normal equation \(D_\gamma z=-qz\), is
\[
 E[1+sa-a'+a'z^2-(ba+psM(s))z+
 z\{h''(1-z^2)-h'(s-bz)+qh\}]=0.
\]
Primes differentiate in s. By symmetry take \(t\ge0\). The Bernstein check gives \(h\ge0\) there. For \(z\ge0\) substitute \(q=.14,\ p=.895753,\ M=M_+\) of R93. For \(z\le0\) substitute \(q=324(1-z^2),\ p=.845,\ M=M_-\) obtained by replacing 1.5 in the last term of \(M_+\) by 1. These substitutions give lower bounds. Use the same two triangles as R93 with \(|z|\), dividing by \(t^2\) or \(z^2\); the only difference to S77's expansion on the negative triangle with constant 324 is the additional term \(324 H_j x_0^{j+1}v^3\) on the first triangle and its corresponding image on the other, including \(H_6=-\sum_{j=1}^5 H_j\). Check at .40 and \(b_+\) by affinity.

Use degrees (14,9) and (14,24), eight equal pieces of the first variable, and knots \(0,.50,.78,.90,.96,1\) in the second. The degree-14 coefficients of \(h/[t^3(1-x_0)]\) on the same eight pieces exceed \(4\cdot10^{-8}\). The minima for the two triangles simultaneously over both signs and both pressure endpoints exceed in row order

    .00494 .00741 .00253 .000132 .000563 .000178 .000702.

These direct rational binomial expansions prove positivity off the zero pair and contradict the expectation. This is only a necessary support condition at prospective contacts.
