# V61. Sign certificate for the frozen-switch spectral inequality V60

Use [V060](V060-FROZEN-KNOT-ANGULAR-COMPARISON-RANK-FOUR.md)'s exact geometry and notation throughout, including the factors $1/8,1/16$ in $W,L$. This note proves the needed pointwise inequality
\[
 Q\ge10^{-5}\big((r-R)^2+G\big)
 \tag{61.1}
\]
for both pressure strips below, all four $(K,\ell)\in\mathcal K$, $0\le\omega\le.0106$ and $h=1.65\le u\le r\le M$. Thus, conditional on the global-departure hypotheses, the only rank-four contact on $[\tau_{34},.628]$ is the centered rank-four ball at $\tau_{34}$. V59 covers the rest of the three-ball arc. This is a **rank-four obstruction**, not a proof that there are no departures of any rank.

| case | $[b_0,b_1]$ | $M$ |
|---|---|---:|
| I | [.57659,.615] |8.8|
| II | [.615,.638] |8|

With $D=(r+2)/3$, $s=(r-R)/D$, the next three rows in each block divided by $10^{11}$ are in order the coefficients of $Y$ on $s^1,\ldots,s^{13}$ (no constant term), $\eta$ on $s^0,\ldots,s^{13}$, and $v$ on $s^2,s^4,s^6,s^8$ only. In particular $v\ge0$, $v(R)=v'(R)=0$; $\eta$ need not have one sign. Both choices obey $0<k=Y'(R)/p<.41$.

```
I:
  (28794775237, 3818998931, -31010606120, -20392996229, 14546197847, -77730750024, 188934114924, 381951262943, -1470173231952, 1752885250163, -1030234985568, 304883698677, -36389574436)
  (382347981, 5844115875, 2792964184, -5985432077, 5736060225, 2639729448, 154833777494, -944974759119, 2080562648044, -2384315161885, 1578962022740, -610422277012, 128092243806, -11271159243)
  (1992214041, 20591594366, 30193484992, 30320313274)
II:
  (28908248229, 3181330002, -32871822708, -14683426980, 33565692422, -130081099303, 178433532135, 582314013838, -1864514638752, 2176727578696, -1297068176690, 395293035103, -49008697342)
  (291756798, 5829963894, 4696397521, -7234877603, -18134645893, 43649932185, 240231354946, -1375647329134, 2891975922595, -3286045459774, 2206561535894, -876925808250, 190855902924, -17525549650)
  (2288119680, 28768364357, 1526593564, 47592096535)
```

### 1. Exact switch versus rational anchor

Set $R_0=2.044179603970080832725097017466$. Then
\[
 R_0-10^{-30}<R<R_0 .
\]
For a reproducible elementary bracket, at the lower and upper ends respectively $r_3(F_{\chi_4}(x))$ lies within $10^{-36}$ of

* 1.749477376052817471390573958968938619
* 1.749477376052817471390573958969938619.

Indeed these two enclosures follow by testing the corresponding endpoints in $F_{\chi_3}(y)=F_{\chi_4}(x)$; the signs of $\rho_{\chi_4}(x)-\rho_{\chi_3}(y)$ in those brackets are respectively below $-1.53\cdot10^{-32}$ and above $3.30\cdot10^{-34}$. Use the series of $e^{-z^2/2}$ through indices 52 and 53, also after termwise integration of $\sqrt{2/\pi}\,z^2 e^{-z^2/2}$; $\pi$ can be enclosed to $10^{-44}$ by the alternating series of $16\arctan(1/5)-4\arctan(1/239)$ through degree 69. The known single-crossing criterion fixes the knot.

We first verify the scalar inequality at **rational** $R_0$, always evaluating $\beta,p,k,C,W,L,s$ consistently there. Take the slightly larger upper radius $M+10^{-5}$. In Section 3 we return to the actual $R$ without relying on an approximate equality at the crossing.

### 2. Rational sign trace

Put $J=D^{14}$ and $m_r=(r+h)/2$. The following replacements in the numerator (60.2) suffice.

1. Form $Q-\big((r-R_0)^2+G\big)/50000$. Take $\omega=0,.0106$ by affinity. At each $b=b_0,b_1$ subtract $L v\ell u (b_1-b_0)^2/4$. The coefficient of $b^2$ in $Q$ is exactly $L v\ell u$, nonnegative for the actual $g$, so this pays the interpolation error.
2. The angular intervals have endpoints $H_0,m_r$ with $H_0=r$ or $h$. In the **negative** angular gradient term replace $1/u$ by $(H_0+m_r-u)/(H_0m_r)$, an upper chord. This leaves at most cubic dependence on $u$.
3. Use radial cells
\[
 [R_0,h],\ [R_0,2.5],\ [2.5,3.5],\ldots,[8.5,9.5]
\]
intersected with $[h,M+10^{-5}]$, retaining the reversed orientation of the first cell and omitting empty cells. For the first two cells take center $y=R_0$, otherwise $y=3,4,\ldots,9$ respectively, **before** intersection. Put
\[
 G_y=\sum_{j=0}^{19}d_j(r-y)^j,\qquad d_1=-y d_0,\quad j d_j=-y d_{j-1}-d_{j-2}\quad(j\ge2).
\]
Take $d_0=1$ when $y=R_0$. For the other centers $10^{18}d_0$ in order is
\[
 89755598623214853,\quad2710384225924941,\quad30109648983107,\quad
 123051253486,\quad185000077,\quad102321,\quad21.
\]
The initial errors are below $10^{-18}$ (exponential series through indices 200 and 201). For $y=R_0$ take both $g=G_y\pm10^{-13}(r-R_0)^2$; elsewhere take both $g=G_y\pm10^{-14}$. These bracket the exact value: the Taylor error is at most $9\cdot19!!\,|r-y|^{20}/20!$ by the Gaussian characteristic function, and the initial error propagates by at most $\exp(9/2+1/8)$. Both endpoint substitutions suffice because all dependence on $g$ is affine except the **concave** term $-8\tau uW^2$.

For explicit summation write $Q_*$ for the result of the three steps above. On a cell $[l,w]$ the degree-60 Bernstein row is
\[
 B_i(F)=\sum_{j=0}^{i}\frac{\binom ij}{\binom{60}j}[z^j]F(l+(w-l)z).
\]
Use the cubic
\[
 A+B\xi+C_1\xi^2+E\xi^3=
 \frac{B_i\!\left(tJm_r(1+\xi)^3\,Q_*\left(r,\frac{H_0+m_r\xi}{1+\xi}\right)\right)}
 {B_i(tJm_r)}.
\]
Here $H_0$, $m_r$ and the substitution for $u$ all precede applying $B_i$. The denominator is positive even in the reversed cell, since it is the Bernstein expansion of a product of positive affine factors. All numerator denominators in $r$ cancel: $D^{14}$ clears both $Y',\eta'$ and $\phi'^2$, $t$ clears radial denominators, and $m_r$ clears the chord. For example $D^{j+1}f'=D(D^jf)'-jD^jf/3$. Degree 60 suffices, including $W^2$.

The following are simultaneous strict lower bounds by direct binomial expansion. The special rows are exactly those with $l=R_0,\ H_0=r,\ i=0,1$; there $A=0$ by the double zero in V60. On regular rows test the last column only where $\min(B,C_1)<0$; on special rows test the last column only where $C_1<0$.

| ordinary rows | $A$ | $E$ | $-\Delta$ where needed |
|---|---:|---:|---:|
| I |$1.56\cdot10^{-7}$|.0000151|$2.29\cdot10^{-16}$|
| II |$3.09\cdot10^{-7}$|.0000104|$2.14\cdot10^{-16}$|

| special rows | $B$ | $E$ | $4BE-C_1^2$ where needed |
|---|---:|---:|---:|
| I |.000117|.0000819|$3.58\cdot10^{-8}$|
| II |.000115|.0000844|$3.66\cdot10^{-8}$|

Here $\Delta=B^2C_1^2-4AC_1^3-4B^3 E+18ABC_1 E-27 A^2 E^2$. A regular cubic is positive on $\xi\ge0$ either termwise or because its only real root is negative. The special cubic is $\xi$ times a positive quadratic on that half-line. At the upper endpoint use $E>0$. This proves $Q_*\ge0$ by Bernstein reconstruction. Consequently, with **exact** exponential at $R_0$,
\[
 Q\ge \big((r-R_0)^2+G\big)/50000.
\]

### 3. Moving the anchor

Write $y=r-R$, $z=r-u$ in the original unmodified numerator $Q=\mathcal Q(R,y,z)$, keeping $b,\omega,K,\ell$ as fixed scalar parameters. The exact cancellations in V60 are $\mathcal Q(R,0,0)=\partial_y\mathcal Q(R,0,0)=0$ identically in $R$. We compare $R$ to $R_0$ at fixed $y,z$, so $r,u$ increase by the same amount; the rational case applies since $r\le M+10^{-5}$ there.

Here are generous explicit derivative bounds to justify the tiny shift. Use polydisks of radius $.05$ in $R,y,z$ around real points along the segment to $R_0$, and also along the segments from $(y,z)$ to $(y,0)$ and $(0,0)$ in that order. The real radii and supports on these segments stay between $1.65$ and $8.80001$. Thus $\Re r\ge1.55$, $\Re u\ge1.50$, $|r|,|u|<9$, $|R|<2.1$, $|g|<10$, $|D|>1$, $|s|<2$, $|\partial_r s|<1.4$. For the $s$ bound use $3(|y_{\rm real}|+.05)/(r_{\rm real}+1.9)$, treating the two signs of $y_{\rm real}$. Directly $|\beta|<4$, $|p|>.49$, $|k|,|C|<3$, $|W|<60$, $|L|<5000$. The coefficient rows then give $|Y|,|\eta|<10^6$, $|Y'|,|\eta'|<10^7$, $|v|<300$, $|v'|<3000$, $|\phi|<128$, $|\phi'|<1100$. Substitution bounds $|\mathcal Q|<10^{15}$. Cauchy's derivative estimates give $|\partial_R\partial_z\mathcal Q|,|\partial_R\partial_y^2\mathcal Q|<10^{20}$. Integrating and using both cancellations proves
\[
 |\mathcal Q(R,y,z)-\mathcal Q(R_0,y,z)|\le10^{-10}(z+y^2).
\]
As $G=z(r+u)\ge z$ and $G$ increases in this translation, (61.1) follows.

**Audit scope.** The comparison is spectral and geometric. The scalar polynomial part is a substantial exact coefficient certificate (35,136 and 31,232 cubic rows); it is not an enumeration of sets. A shorter analytical inequality would be preferable. This is an internally checked proof with V60's dependencies, not an external validation or a claim that the full conjecture is settled.

Rank independently replayed all 35,136 and 31,232 coefficient cubics, including the exact double-zero rows. The coordinator independently verified the irrational switch bracket by outward rational bounds (density difference <−1.53577·10⁻³² and >3.31249·10⁻³⁴ at the two ends), the Cauchy error transfer and the first full row package. The geometric cancellation and lower bounds are distinct from the rounded planning values. No historical-priority or external validation claim.
