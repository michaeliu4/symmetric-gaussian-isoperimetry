# V064. Separate smaller proof for the remaining rank-eight and rank-nine contacts

This is Variations' V64 in the [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md) setting. Use [V062](V062-RANK-FIVE-BALL-CONTACTS-AT-0628.md) for the shifted angular test, [S089](S089-BALL-ARC-CONTACTS-RANKS-EIGHT-NINE-AT-0630.md) for the upper .630 bracket, [R087](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md) and [R081](R081-SUPPLEMENTARY-POLAR-RADIUS-BOUNDS.md) for the upper poles, and [S084](S084-MODERATE-PRESSURE-BALL-ARC-SUPPORT.md), [S082](S082-BALL-ARC-SHORT-SUPPORT-USING-PHYSICAL-NORMAL-RANGE.md), [S086](S086-BALL-ARC-SUPPORT-APPENDIX-AT-0638.md) for S77, S75 and S74. This proof uses *only* the even angular gap and the scalar trace from ordinary stability for its angular control, as opposed to the joint tensor estimate in [S093](S093-RANK-EIGHT-NINE-CONTACTS-TO-TAU34.md). It still has a substantial exact scalar sign certificate.

Rank independently ran all 57,120 cubics using BigInt. The global small endpoint coefficients are .00003949230943 and .00003948728653, and the smallest needed negative discriminant magnitude was 1.57726931e-12. Seed discrepancies were below .483 of the last unit. The coordinator independently derived the scalar trace with the centered vector test (its uncentered static form is −b s for a shape-tensor eigenvalue s), checked the angular interpolation, radial displacement, pressure chord, and support/Taylor links. See the [exact replay](V064-rational-sign-replay.md).

**Scoped claim.** Let $n=8$ or $9$. There is no smooth compact centrally symmetric convex stationary, ordinarily even volume-stable core in rank $n$ with
\[
 \tau_{34}\le m\le .630,\qquad P=j_3(m),\qquad 0<b\le b_3(m),\qquad H=u-b.
\]
Here $P$ is probability-normalized Gaussian perimeter, $m$ is interior Gaussian mass, $\nu$ is the outward normal, and $u=x\cdot\nu$. This is a contact exclusion, not a theorem for all sets without the other reductions. It is independent of the joint normal-covariance estimate S80–81.

The central comparison is the V62 even angular gap. A lower-rank round cylinder imitates a contact by using axial directions in the radial graph. In ranks eight and nine a single integrated bound on this tilt is valuable: the S71 trace of the ordinary stability test, without a free dimension, repays its excess. We need neither a squared-curvature multiplier nor an angular covariance majorant.

## 1. The geometric inequality

Write $r=|x|,\ t=r^2,\ X=x-u\nu,\ G=t-u^2$. Write $E$ for normalized Gaussian boundary expectation and $E_0$ for normalized angular expectation on $S^{n-1}$. Use
\[
 a=.6176348,\qquad p=.5286163,\quad L=r\rho_n(r),\quad W=F_n(r)-a,\quad \omega=m-a ,
\]
with $F_n,\rho_n$ the $\chi_n$ distribution and density. Thus $0\le\omega\le .012366$. For $d\le .60627$ and the positive $\tau\le .044$ below,
\[
 P-p+d\omega+2n\tau\omega^2<0.
\]
Indeed $j_3(a)<p,\ b_3(a)>.60627$ by V63, and $-j_3''=(1+2/r_3^2)/j_3>3$ on $[a,.630]$, since $r_3<1.774$ there.

As in V62, $E_0 W=\omega$, $E_0 f=P E[uf/L]$, and $|\nabla_0r|^2=tG/u^2$. For a smooth radial test $\phi$ of this angular graph,
\[
 E_0[2n(2\phi W-W^2)-4n\omega(\phi-W)-|\nabla_0\phi|^2]\le2n\omega^2
\]
by the even spectral gap $2n$ and $\operatorname{Var}_0(\phi-W)\ge0$. The graph is smooth since the origin lies in the interior of the centrally symmetric full-dimensional compact convex core. Use the S71 trace in the form
\[
 E[G-(n-1)(1-bu/2)]\le0 .
\]
For clarity the integrated coordinate drift gives $Et=n-1+bEu$, while the stability test $x_i\nu_j-(E x_i\nu_j)u/(Eu)$ in a principal frame of $E x\nu^\top$, summed over $j$, divided by the corresponding positive eigenvalue and summed over $i$, gives $2Eu^2\ge(n+1)bEu$. This is exactly the trace estimate.

Define
\[
 M_n(f)=[1-bu+(1-n/t)u^2]f-G f'/r,\qquad
 J_3(u)=G/u+r(u-h)(r-u)(u-z)^2/(h z^2u),\quad z=2.65 .
\]
Primes denote physical $r$ derivatives. Use the row's lower support $h$, so $J_3(u)\ge G/u$. For radial functions $Y,\eta$, the integrated negative surface divergence of $[Y+(r-u)\eta]X/L$ is zero. Multiplying its integrand by $L$ gives $M_n(Y)+(r-u)M_n(\eta)+\eta G(KH-1/r)$ for $K=A(X,X)/(GH)$ with $A=d\nu$, as in V60. Convexity gives $0\le K\le1$ (take $K=0$ if $GH=0$). With $w\ge0$ the preceding inequalities therefore give
\[
 E[\min_{K=0,1}Q_K/L]<0,
\]
where
\[
\begin{aligned}
 Q_K={}&L-pu+duW+\tau\{2nu(2\phi W-W^2)-4n\omega u(\phi-W)-tJ_3(u)\phi'^2\}\\
       &+M_n(Y)+(r-u)M_n(\eta)+\eta G(KH-1/r)\\
       &+wL[G-(n-1)(1-bu/2)] .
\end{aligned}
\]
We show that both endpoint numerators are strictly positive.

## 2. Apertures and coefficients

By G74's hazard bounds $b>.521$ for $n=8$ and $b>.514$ for $n=9$. We have $b\le b_3(.630)<.646$ by S79's radius bound, and $b\le2/\sqrt{10}<.633$ in rank nine by R27. The following rows cover the whole range with $h\le u\le r\le M$.

| row | $n$ | $[b_0,b_1]$ | $h$ | $M$ | $\tau$ | $\phi$ coefficients on $s^1,\ldots,s^6$ |
|---|---:|---|---:|---:|---:|---|
|1|8|[0.521,0.55]|2.05|11.6|0.032|0.788, -0.38, -0.117, 0.215, -0.087, 0.0115|
|2|8|[0.55,0.56]|1.98|10.5|0.036|0.763, -0.38, -0.086, 0.191, -0.0825, 0.012|
|3|8|[0.56,0.57]|1.9|10.5|0.041|0.734, -0.374, -0.075, 0.184, -0.0804, 0.0113|
|4|8|[0.57,0.58]|1.79|10.5|0.042|0.715, -0.347, -0.079, 0.143, -0.0398, 0.0004|
|5|8|[0.58,0.611]|1.65|9.9|0.043|0.696, -0.305, -0.108, 0.103, 0.0142, -0.0159|
|6|8|[0.611,0.646]|1.65|8.5|0.044|0.701, -0.276, -0.141, 0.09, 0.049, -0.0291|
|7|9|[0.514,0.55]|2.05|12|0.03|0.776, -0.384, -0.098, 0.198, -0.08, 0.0102|
|8|9|[0.55,0.58]|1.79|11|0.038|0.715, -0.328, -0.103, 0.123, -0.006, -0.0098|
|9|9|[0.58,0.633]|1.58|10.4|0.042|0.669, -0.258, -0.129, 0.078, 0.0404, -0.0223|

Use R87 for all upper radii except row 6, where R77 rows 2–3 suffice. Lower supports come from S77 for rows 1, 2, 3, 7; S75 for rows 4, 8; and S74 for rows 5, 6, 9. In particular the $1.65$ rows have $M\le10$, whereas $1.58$ needs no upper radius.

Use $D=(r+2)/3$, $s=(r-R)/D$ with $R=2.92$ for rank eight and $R=3.1$ for rank nine. Use $Y=Y_0-k(b-b_0)$ and interpolate $d$ affinely from $d_0$ to $d_1$. In each row below the three lists are ascending coefficients of $Y_0,\eta$ in $s$ followed by $(k,d_0,d_1,w)$, all divided by $10^{11}$. Thus $k,w\ge0$ and $\max d_i\le .60627$; $\eta$ has no sign requirement.

```
1:
  (2607999330, 32553916998, 2296526726, -59845662979, -26082390983, 76972611657, 34107542496, -90741707369, 16170721361, 57468857614, -52966143853, 15599841604, 836448273, -846236619)
  (929391653, 3795279423, 2382378570, -1892798239, -11710705288, -15279311715, 76865955720, -42989693584, -108328085335, 196903589304, -142677823712, 53825149382, -10419792723, 820699325)
  (0, 43622661621, 44318295202, 67132863)
2:
  (282547698, 32539782905, 6119455840, -59518460528, -32830343051, 62100482980, 66503580774, -55193772376, -72441798923, 62764752180, 22864741945, -39898099401, 15333511235, -2001018540)
  (632452548, 3188948502, 2672279012, -3558635809, -1675958049, -9693494020, 5222165128, 35592845570, -43570261622, -8277528351, 47056876549, -36050334865, 11971257213, -1531054259)
  (4688000604, 51950111672, 52502670535, 154357934)
3:
  (-2082944069, 32591540174, 10027369424, -60359380502, -35717196665, 61624860417, 60539584496, -46735733879, -55018013738, 37787095207, 17266359635, -17970353999, 3751178255, -52326793)
  (375330697, 2441885518, 3142304452, -3037933201, -2553626170, -6327898916, 5623501007, 20661608582, -29660422921, 1284974373, 24337194056, -21299444011, 7701009096, -1057900477)
  (9014447775, 60005269331, 60627000000, 269973391)
4:
  (-2064042707, 33132179487, 9040473168, -60463616040, -33742673570, 59932771837, 59625811999, -46806402376, -52592547478, 37760736424, 14844186275, -16505122833, 3522884360, -64529068)
  (356861994, 2421521112, 3287579979, -3256744870, -2615487304, -5342839669, 5118775080, 19196903806, -28108232700, 1486219515, 23188247760, -20480751464, 7430296013, -1021401415)
  (3397112384, 60167175293, 60627000000, 310868061)
5:
  (-1813470703, 33747850688, 7210291709, -58609961624, -27953987679, 48668189739, 47317889114, -20382502600, -42838524403, 5441925070, 21605591342, -3069795226, -5028274013, 1435202395)
  (328003907, 2358753373, 3427888609, -4115813447, -5011634008, 6481869909, 2511634017, -7787824629, -1048347093, 8540639128, -1864591824, -4814340091, 3289065718, -621297969)
  (0, 59536347042, 60627000000, 358955528)
6:
  (-1590443563, 33442469111, 6424514919, -55959568395, -24261328663, 42730229708, 37296583088, -14043818440, -27065381486, 2097617679, 7735654451, -123791491, 219067988, -548718181)
  (304315551, 2160070942, 3182241134, -4607599755, -7427223149, 11842679413, 10288501586, -22353462574, -10139712865, 28273881439, -304225360, -19059176301, 11003265540, -1907898734)
  (0, 59749610425, 60627000000, 423181945)
7:
  (1079275312, 34830550336, 3108279333, -65536830549, -31560962654, 72905536282, 76878522955, -81450862968, -88654048462, 109669741722, 16102982255, -68233664748, 33636209538, -5355893690)
  (681376065, 3746141464, 2961657668, -7126455688, -114811981, -1549670727, -4937345279, 36652947388, -35607078943, -22074165201, 59086917090, -40726110315, 12423277706, -1446892746)
  (4023953995, 47399517009, 49316754848, 182776152)
8:
  (-1871227578, 35266386942, 6940633659, -66952235902, -31352274730, 67256223909, 59304011813, -45006366630, -54010603868, 24841133058, 22456750466, -9475480658, -3107415929, 1343216491)
  (359845236, 2496591147, 3419491406, -4239631243, -3630190714, 916108693, 3088158113, 3969573699, -10202043997, 5014956265, 5345698472, -8196792174, 3915643462, -652848502)
  (7386898942, 58448600401, 60140866794, 322095528)
9:
  (-1921784896, 36586137755, 5139380152, -67818027411, -26830453153, 60560362852, 52081730389, -25457073208, -51652065311, 5632597354, 28004741974, -3938559883, -6445825387, 1826067566)
  (300406075, 2230744524, 3359285691, -3483437173, -4861961904, 7162236896, -2576113522, -9160471529, 11995563595, 988070930, -7165906440, 2465318804, 427069161, -224893386)
  (0, 59175174445, 60627000000, 521935421)
```

## 3. Explicit scalar verification

Use the V62 scalar scheme with these precise changes. Take $K=0,1$, $\omega=0,.012366$, $b=b_0,b_1$. Subtract $ku(b_1-b_0)^2/4$ to cover the pressure interpolation since $ku$ is the only quadratic coefficient in $b$. The new scalar trace term is affine in $b$.

For $y=2,\ldots,12$ use the positive-length intersections of $[y-.5,y+.5]$ with $[h,M]$. Write $g=\alpha_n e^{-r^2/2}$ where $\alpha_8=1/48$ and $\alpha_9=\sqrt{2/\pi}/105$. Approximate by
\[
 g_*=\sum_{j=0}^{23}c_j(r-y)^j,\quad j c_j=-y c_{j-1}-c_{j-2},\quad c_{-1}=0,\qquad
 L_*=r^n g_*,\quad W_*=f_0-a+\int_y^r x^{n-1}g_*(x)\,dx.
\]
Here are the seeds $10^{28} c_0,10^{20} f_0$, by center and rank:

```
 y  n=8: c0, f0                                      n=9: c0, f0
 2  28194850674294310811249895 14287653950145295134  10283993621559628942964610 8858747316832082860
 3  2314374278800480520029820 65770404416540893109   844161602273906128686162 56272581108613293590
 4  69888047479689966421123 95761988800831600436     25491471574263876528395 93311841222587328700
 5  776386077516389790193 99844544215698893272       283184669473199563411 99702881951408237819
 6  3172912446815130924 99998243983335434634         1157311019013959140 99996035341201957154
 7  4770280928428235 99999993642217281400            1739946744450399 99999983401835259221
 8  2638367822728 99999999992393480032               962337349245 99999999977430293209
 9  536824398 99999999999996925075                   195805211 99999999999989773518
10  40182 99999999999999999573                       14656 99999999999999998426
11  1 100000000000000000000                          0 100000000000000000000
12  0 100000000000000000000                          0 100000000000000000000
```

The seed errors are below one last unit by using the alternating exponential terms through indices 380 and 381, also after integrating $x^{n-1}g(x)$ from zero. Use the Machin bounds of V61 for $\pi$. By the Gaussian characteristic function the Taylor error for $g$ is at most $23!!\,2^{-24}/(48\cdot24!)$, and the seed error propagates by at most $\exp(6+1/8)$. Thus $|g_*-g|<10^{-21}$, $|L_*-L|<10^{-11}$ and $|W_*-W|<10^{-12}$. As $|s|<2$, $|\phi|<16$, $|W|\le1$, $r\le12$ and $w<.006$, substitution in $Q_K$ costs less than $10^{-8}$.

Use $Q_*$ equal to $Q_K$ with those substitutions, minus $ku(b_1-b_0)^2/4+.00002$. Let $J=D^{14}$. For a cell $[l,v]$ write
\[
 B_i(P)=\sum_{j=0}^i\frac{\binom ij}{\binom{84}j}[x^j]P(l+(v-l)x),\qquad 0\le i\le84.
\]
Compute
\[
 A+B\xi+C\xi^2+E_1\xi^3
 =\frac{B_i[tJ(1+\xi)^3 Q_*(r,(h+r\xi)/(1+\xi))]}{B_i(tJ)}.
\]
Use the cubic expression for $J_3$ in V62 with $z=2.65$. Degree 84 suffices: $W_*$ has degree at most $32$, so its square contributes at most $2+14+1+64=81$. All denominators clear as in V62. Simultaneously on all rows, the resulting coefficient bounds by direct finite expansion are
\[
 A>1/30000,\qquad E_1>1/30000,\qquad
 -\Delta>10^{-12}\quad\text{if }\min(B,C)<0,\qquad
 \Delta=B^2C^2-4AC^3-4B^3 E_1+18ABCE_1-27A^2 E_1^2.
\]
For audit, the smallest end coefficients are on row 8 (both above .00003948), and the smallest needed negative-discriminant magnitude is on row 2 (above $1.577\cdot10^{-12}$). As before either all coefficients are nonnegative with positive endpoints, or the only real root is negative. The cubic sign and Bernstein reconstruction yield $Q_K>10^{-5}$ after paying for interpolation and the approximation. This contradicts the integrated inequality and proves the scoped claim.

This is a short geometric reduction with a substantial scalar coefficient certificate (57,120 cubic rows), not an enumeration of candidate surfaces. It yields only the two stated ranks and makes no assertion of external validation.