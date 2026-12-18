# V063. Exclude rank-five contacts through the whole lower rank-three-ball range

Variations' V63, in the contact setting of [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md). The long-pole coupled R91a input is now [R090](R090-COUPLED-LONG-POLE-CURVATURE-RANK-FIVE.md), radii are in [R087](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md) and [R088](R088-REFINED-LONG-SUPPORT-RANKS-FIVE-TO-SEVEN.md), and S74 is [S086](S086-BALL-ARC-SUPPORT-APPENDIX-AT-0638.md). Variations' check and [runnable supplement](V063-rational-sign-replay.md) include exact scalar anchors. Rank independently replayed all 28,704 cubics from the coefficient data; Transport cold-read the geometric and aperture steps. The coordinator independently checked the signed long-pole q inequality and rechecked the R91a polar and loss margins. Together with [V062](V062-RANK-FIVE-BALL-CONTACTS-AT-0628.md) and [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md) this covers rank five throughout the current prospective rank-three-ball arc. No other rank is excluded by V063 alone.

**Claim.** Under V62's ordinary even-volume-stable, smooth compact centrally symmetric convex stationary hypotheses in rank five, there is no contact
\[
 \tau_{34}\le m\le .628,\qquad P=j_3(m),\qquad 0<b\le b_3(m).
\]
This addresses one rank in G74, not the arbitrary-set theorem. The geometric point is that a long pole cannot coexist with the distribution of support and curvature that makes a compact boundary imitate a lower-rank cylinder in the shifted angular comparison. The axis is therefore not treated just as a circumradius bound.

### 1. The pole alternative

Use the notation of V62, except for the parameters specified here. The hazard comparison S59 gives $b>.5567$, because
\[
 A_5(.5567)<1.38246<1.38248<j_3(\tau_{34})/(1-\tau_{34}),\qquad .6176348<\tau_{34}<.6176349 .
\]
Also $b\le b_3(.628)<.639$. Use the following strips. $M$ is the upper radial bound for that row. Let $\mathscr L$ denote the actual circumradius.

| row | $[b_0,b_1]$ | condition | $M$ | $\gamma$ | $\tau$ |
|---|---|---|---:|---:|---:|
| A | [.5567,.580] | $\mathscr L\le8.3$ |8.3|0|.052|
| B | [.580,.605] | $\mathscr L\le7.9$ |7.9|0|.052|
| C | [.605,.620] | $\mathscr L\le7.6$ |7.6|0|.052|
| D | [.620,.639] | all |7.8|0|.055|
| A+ | [.5567,.580] | $\mathscr L\ge8.3$ |9.7|.105|0|
| B+ | [.580,.605] | $\mathscr L\ge7.9$ |9.7|.109|0|
| C+ | [.605,.620] | $\mathscr L\ge7.6$ |8.4|.113|.055|

The needed $M$ on D, A+/B+ and C+ follow respectively from R89, R85 and R89a. S74 gives $u\ge h=1.65$ throughout. On the three plus rows R91a gives the additional averaged inequality
\[
 E\big[\lambda(q-.5)+.157-(u-2.05)^2\big]<0,\qquad
 q=|A|^2,\qquad \lambda=\gamma/.15 .
 \tag{63.1}
\]
The square here is no smaller than its positive-part version. R91a is essential: (63.1) is **not** asserted for shorter axes. It comes from retaining the $q$ budget in the lower bound for the axial moment, rather than replacing $3-Eq$ by a pressure-only constant. In particular R91a uses the simultaneous-coordinate stability estimate and a scalar AM–GM tangent with the indicated $\gamma$.

With $\alpha=A(X,X)/G$ as in V60, $0\le\alpha\le H$, and
\[
 q\ge \alpha^2+(H-\alpha)^2/3.
\]
Retaining the two tangent bounds $q/H^2\ge 1/3-2K/3,\,1/4$ at $K=\alpha/H$ reduces any affine expression in $\alpha,q$ with nonnegative $q$ coefficient to its minimum over
\[
 (\alpha,q)=(KH,\ell H^2),\quad
 (K,\ell)=(0,1/3),(1/8,1/4),(1,1/4).
\]
This includes $GH=0$ by the same convention as V60. On the four ordinary rows the $q$ coefficient is zero and only $K=0,1$ are needed.

### 2. The shifted comparison

As in V62 use $W=F_5(r)-a$, $\omega=m-a$, and upper bounds $j_3(a)<p$, $d_i\le b_3(a)$. Use these parameters:
\[
\begin{array}{c|rrrr}
 &a & p & \omega_{\max} & \max d_i \text{ allowed}\\ \hline
 \text{except D} &.6176348&.5286163&.010366&.60627\\
 \text{D} &.622&.52593986&.006&.61994
\end{array}
\]
Indeed $.61994<b_3(.622)<.620$, so $m\ge.622$ on row D. For example the two lower mass radii satisfy $1.74947728<r_3(.6176348)<1.74947730$ and $1.757755971<r_3(.622)<1.757755973$. The scalar inequalities here and in Section 1 follow by the exponential and integrated-density series of V62 and the knot bracket in V61. As before $-j_3''>3$ on the whole mass interval. Hence
\[
 P-p+d\omega+10\tau\omega^2<0
\]
for the pressure-interpolated $d$ below.

Set $s=(r-2.3)/D$, $D=(r+2)/3$ (this letter as a function is distinct from the row named D), and use $z=2.05$ in V62's cubic majorant $J_3(u)$. Use
\[
 \phi=\begin{cases}
 .735s-.39s^2-.073s^3+.22s^4-.116s^5+.021s^6 &\text{for A--D},\\
 .69s-.373s^2-.035s^3+.16s^4-.08s^5+.013s^6&\text{for A+, B+, C+}.
 \end{cases}
\]
In fact A+ and B+ do not need $\phi$ because $\tau=0$. Let $Q_K$ be the exact numerator in V62, using all the new parameters above, with $d$ linearly interpolating $d_0,d_1$ and $Y=Y_0-k(b-b_0)$. Form
\[
 \mathcal Q_{K,\ell}=Q_K+wL[\lambda(\ell(u-b)^2-.5)+.157-(u-2.05)^2].
\]
Here $w=0$ on A--D. Combining the V62 divergence and spherical gap with (63.1) and the tangent polygon gives
\[
 E\left[\min_{K,\ell}\mathcal Q_{K,\ell}/L\right]<0 .
\]
The following coefficients are ascending in $s$, in rows $Y_0,\eta,(k,d_0,d_1,w)$; divide all by $10^{11}$. In particular $k,w\ge0$.

```
A:
  (-179778122, 27274254129, 8900849966, -36777862561, -24191300473, 12452907107, 25776140992, 99589248195, -148017373323, -131210931351, 402206722548, -334827351499, 124829777575, -17916739403)
  (438646348, 2718885145, 2498031449, -4123275657, 5606591052, 8256861719, -69484572860, 28704873641, 272518790543, -572202702644, 526108775024, -257721205523, 65586127996, -6825051040)
  (7587029876, 57027733531, 58462555332, 0)
B:
  (-414983984, 27453256787, 9143899463, -37520251152, -27814307096, 25158444645, 51396925366, -7870151632, -101992377746, 61149683864, 87962740892, -130101080964, 62079177713, -10478496525)
  (349598053, 2420033272, 3333005833, -3434089422, 2873878244, -6242569595, -45917920643, 111412136869, -1246273890, -238798358488, 317243563094, -189016879480, 55313122725, -6455046783)
  (9733944645, 58688791910, 60420961301, 0)
C:
  (-494185597, 27670697709, 9233067345, -37935222446, -27780468572, 27504490881, 54502702144, -13210463377, -117965985588, 82102052203, 105697083588, -171699107085, 86128274914, -15115050331)
  (266089342, 2163901543, 3838455946, -3162790153, -1276538103, -2365774185, -42855348752, 103786076282, 20151777750, -290463079594, 380044757601, -227996129583, 67295523913, -7901095169)
  (3268548668, 59912315800, 60627000000, 0)
D:
  (-670790218, 27031650456, 10191291150, -36800650786, -29081080741, 20926019740, 57951162847, 11290983326, -143001549379, 56752596462, 159527946637, -203212945635, 92832048956, -15310936049)
  (270446703, 2013051098, 3034987940, -3102229834, 4079489778, -3373181342, -62687578451, 120865387687, 45502291198, -340759952277, 411240621645, -234811977803, 66798670261, -7616326107)
  (3686325127, 61085055963, 61994000000, 0)
A+:
  (16696396106, 40395482266, -11041013412, -44416499599, -33606129792, 21608563701, 101921229737, 25550091087, -196029496554, -84223936160, 462042586558, -411933049541, 153728115966, -21429096831)
  (1706323021, 5215210219, 2597132352, -7995323115, 51624126583, -103813883725, 23356718029, -10965533005, 384012538906, -786901328049, 707742234695, -334470510799, 81360164026, -8050346871)
  (0, 0, 14591370, 5827621513)
B+:
  (17187784558, 40569339405, -10587981517, -36515639002, -41212734060, -38429708428, 175017466927, 173166210757, -468289813395, -100197444746, 774101263785, -676826352656, 245879904213, -33419213640)
  (1461245913, 5339646732, 1791251684, -20164066055, 89500476855, -68739155249, -202745581891, 177371582992, 619212184772, -1359636524073, 1189062671373, -543201033539, 128104337244, -12333933620)
  (0, 0, 45413133, 6553416333)
C+:
  (-308674288, 29066790801, 10585550184, -40464172817, -34369742814, 29897114830, 77225836705, -20804769977, -145671311567, 82781671738, 139439665389, -189740196408, 85295812590, -13586851197)
  (211593911, 1567285600, 2515117882, 1186512179, 8896846823, -36671627332, -23549802217, 122811373058, -6081663105, -262123092461, 336576323766, -190767800186, 52736055346, -5785980722)
  (13264726496, 59472649785, 60627000000, 635251917)
```

### 3. Scalar check

Retain V62's degree-19 $g_*$, integrated $W_*$, $L_*$ and physical radial cells. Add the seed row $y=10$, $10^{23}c_0=5$, $10^{19} f_0=9999999999999999999$. The same series through indices 240 and 241, with next-term bounds, check these seeds as well ($10^{23}g(10)$ between 5.12 and 5.14 and $10^{19}(1-F_5(10))$ between .52 and .54). The V62 errors remain $<10^{-16}$ for $g$, $<10^{-11}$ for $L$ and $<10^{-12}$ for $W$ even with seed propagation factor $\exp(5+1/8)$. Since $|\phi|<32$, $|u|\le9.7$, $w<.07$ and the extra square bracket in $\mathcal Q$ is bounded in absolute value by 100, the total error is below $10^{-8}$.

Use the endpoints of $\omega$ (one choice when $\tau=0$), the indicated vertices, and $b=b_0,b_1$. Apply exactly V62's degree-68 Bernstein rows and homogenized cubic test to
\[
 \mathcal Q_*=
 \mathcal Q_{K,\ell}-
 [ku+wL\lambda\ell](b_1-b_0)^2/4-.00002
\]
with $L,W$ replaced everywhere by $L_*,W_*$. The chord coefficient in brackets is the pressure-quadratic coefficient before replacement. The degree bound in V62 is unchanged. Here are simultaneous lower bounds from the finite coefficient sums (use the discriminant only when $\min(B,C)<0$):

| row | $A$ | $E_1$ | $-\Delta$ where needed |
|---|---:|---:|---:|
| A |.0000161|.0000161|$3.674\cdot10^{-13}$|
| B |.0000366|.0000966|$2.733\cdot10^{-14}$|
| C |.000160|.000432|$4.359\cdot10^{-12}$|
| D |.000320|.000320|$2.223\cdot10^{-11}$|
| A+ |.009624|.009624|$1.075\cdot10^{-4}$|
| B+ |.001283|.001283|$1.050\cdot10^{-8}$|
| C+ |.000426|.000426|$8.873\cdot10^{-11}$|

The cubic sign, Bernstein reconstruction, pressure interpolation and error allowance now prove $\mathcal Q_{K,\ell}>10^{-5}$, the required contradiction. This is an explicit scalar sign certificate (3,864 cubic rows in each of A--D, 3,726 each in A+ and B+, 5,796 in C+); the geometric deletion of long cylinders is conditional on R91a. The conclusion here plus V62 is only the rank-five contact exclusion through .638.