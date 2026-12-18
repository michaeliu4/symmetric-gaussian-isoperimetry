# V78. Eighth-branch comparison, rank ten

**Claim.** There is no smooth compact centrally symmetric convex ordinarily even volume-stable stationary rank-ten core with
\[
 H=u-b,\quad \tau_{89}\le m\le \tau_{78},\quad
 P=j_8(m),\quad .34923\le b\le b_8(m).
\]
The pressure floor is an input from R121 in the eventual contact application. The argument is V76 with different parameters and a substantial reproducible rational scalar check.

Use V76 §§1–2 in dimension $n=10,d=9$, now taking
\[
 R=3.18,\quad \beta=R-9/R,\quad a=.56917072,\quad
 p=.55163529,\quad \bar p=.551636,\quad \sigma=.36251477,\quad
 \mu=.70,\quad\zeta=.72 .
\]
These are non-knot parameters: W and $\omega$ use a as anchor, p is a supporting intercept. By V77's endpoint brackets, $0<\tau_{89}-a<3\cdot10^{-9}$, $3<b_8'<3.43$ on the slightly enlarged interval, $j_8(a)<p$ and $b_8(a)>\sigma+10^{-9}$. Therefore $0\le\omega\le .00513,\ \omega\ge .29(b-.36252)_+$ and $P\le p-(\sigma+10^{-9})\omega-1.5\omega^2$. Also [R121–123](RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md) apply with the V77 bounds $.95723<P/m<.96920$, $P/(1-m)>1.2804034$. Use $r\le18.5$ and these rows for $u\ge h,\ \omega\ge\omega_0,\ 3-Eq\le C_*$:

    b₀       b₁       h       ω₀      C*
    .34923   .36      2.215   0       2.148
    .36      .37      2.125   0       2.183
    .37      .37991   2.045   .0021   2.217

Use V67's spectral test with $\Lambda=1,\ U_c=2.95,\ U_*=3.22,\ D>.31$, as in V76 but $\eta_*=(U_c-\zeta)/10=.223$. Keep the R98 Loewner interpolation including the reciprocal trace inequality $\mathrm{tr}(NT^{-1}N)\ge D$; diagonalizing only $T-\zeta N$ does not suffice here. The knots and six price constants are in [V78-replay](V078-chi8-rank-10-replay.py) in the V76 order. The three cleared spectral polynomials on their pieces have degree-16 Bernstein minima respectively above $.00000466,.00000470,.00000474$; the variance-absorption reserve $C'+b_1U_*^2/(2n)$ exceeds $.1608$. Thus $E{\cal B}(u)\ge\|(T-\zeta N)^\circ\|^2$. The remaining geometric comparison and pressure corrections in V76 are unchanged except for the parameters above. We have $v=.0003,\ 0<\theta<1,\ .04<\alpha<.08,\ 18<\lambda<25$ throughout. Use the same vertices, integer-array scales, and non-knot interpolation.

Run the V76 signed scalar sign test through $r=18.5$, with integer seed centers 2 through 18. Each row has 35,088 initial j tests. No failed v or angular tests. Maximum accepted (j,r) rectangle depths are $(8,4),(7,3),(7,2)$, counting only final accepted subrectangles. The jet errors remain below $10^{-23}$ in L,W, using $18.5^{10}37!!/(384\cdot38!\cdot2^{38})<7.0\cdot10^{-25}$. For the sensitivity estimate $|s|<2.86,\ |s'|<1.02,\ |e|<1.23$. Absolute coefficient sums bound $(|\phi|,|\Psi|,|\psi|)$ by $(1600,10,16)$, r derivatives by $(3600,20,42)$ and u derivatives by $(52,.45,.75)$. These give $|\mathcal D|<10^9$ and the same combined L,W sensitivity $<10^{16}$ as in V76. Hence the sign margin $10^{-6}$ survives in the exact comparison. This contradicts (72.3) and proves the claim.

Only the three-row V78-replay with $h=2.215,2.125,2.045$ accompanies this note. An exploratory fit using lower h and a mismatched angular shift failed the scalar test; it is superseded and not evidence for this claim.

**Internal check:** Rank independently verified the switches/price and all three exact angular strips; [independent code](V078-chi8-rank-10-independent.js) and [output](V078-chi8-rank-10-independent.out). This pressure strip fits the prospective eighth-branch aperture only.
