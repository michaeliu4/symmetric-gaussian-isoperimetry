# V062. Independent rank-five contact exclusion up to the .628 anchor

Variation's separate certificate covers only **.628 ≤ m ≤ .638** in effective rank five. Links: [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md), [V059](V059-RANK-FOUR-BALL-CONTACTS-AT-0628.md), [V060](V060-FROZEN-KNOT-ANGULAR-COMPARISON-RANK-FOUR.md), [R088](R088-REFINED-LONG-SUPPORT-RANKS-FIVE-TO-SEVEN.md), [R083](R083-LOW-PRESSURE-RANKS-FIVE-TO-SEVEN-SUPPORT.md), and [S086](S086-BALL-ARC-SUPPORT-APPENDIX-AT-0638.md). The coordinator checked the angular/first-variation interface and support apertures; Rank independently implemented a BigInt check and reproduced all 8,280 scalar cubics and seed bounds. See [replay](V062-rational-sign-replay.md).

**Statement.** There is no smooth compact centrally symmetric convex stationary body in rank five, ordinarily even volume-stable, with
\[
 .628\le m\le .638,\quad P=j_3(m),\qquad 0<b\le b_3(m),\quad H=u-b .
\]
Use the probability and shape conventions of V60. This excludes one possible contact type in G74. It does not by itself prove the profile for arbitrary sets, nor rule out lower masses in this rank. Unlike V60 this proof needs no support Laplacian or squared-curvature term. It does use S59, S74 and the stated ordinary-stability aperture bounds.

### 1. Geometry and analytic inputs

Write $F_i,\rho_i$ for the CDF and density of $\chi_i$, $j_i=\rho_i\circ F_i^{-1}$, $b_i=-j_i'$. Use
\[
 t=r^2,\quad r=|x|,\quad \nu=\text{outward normal},\quad u=x\cdot\nu,\quad X=x-u\nu,\quad G=t-u^2,\quad h=1.65.
\]
By S59 the increasing hazard at the stationary sphere of pressure $b$ in rank five is $\ge P/(1-m)$. The relevant bounds are
\[
 A_5(.589)<1.40352<1.40366< j_3(.628)/.372,\quad b_3(.638)<.671,\qquad
 j_3(.628)<p:=.522163786,\quad b_3(.628)>.63875.
\]
Indeed $A_5(b)=\rho_5(y)/(1-F_5(y))$ at $y=(b+\sqrt{b^2+16})/2$. Use V59's bounds at .628 and $1.78847620<r_3(.638)<1.78847621$; the scalar tests follow also from the series below. In particular $.589<b<.671$. For each of the following two strips, $r\le M$ by R89a and R89/R80, respectively. S74 then yields $h\le u\le r$.

| strip | $[b_0,b_1]$ | $M$ |
|---|---|---:|
| I | [.589,.620] | 8.6 |
| II | [.620,.671] | 8 |

Choose the **mass** anchor $a=.628$, independent of the radial polynomial origin $R=2.32$. Put
\[
 L=r\rho_5(r),\quad W=F_5(r)-a,\quad \omega=m-a,\qquad
 s=\frac{r-R}{D},\quad D=\frac{r+2}3,\quad \tau=.055,
\]
\[
 \phi=.71s-.385s^2-.045s^3+.175s^4-.09s^5+.015s^6 .
\]
On the unit angular sphere $S^4$, denote normalized averaging by $E_0$ and let $E$ denote normalized Gaussian boundary averaging. As in V60, $E_0 W=\omega$, $E_0 (L/u)=P$, $E_0 f=P E[uf/L]$, $|\nabla_0r|^2=tG/u^2$. The even spectral gap 10 and $\operatorname{Var}_0(\phi-W)\ge0$ give
\[
 E_0[10(2\phi W-W^2)-20\omega(\phi-W)-|\nabla_0\phi|^2]\le 10\omega^2.
\]
In particular we do not need to divide by the variance or assume a nondegenerate angular graph. For any $d\le.63875$,
\[
 P-p+d\omega +10\tau\omega^2<0,
\]
since $-j_3''=(1+2/r_3^2)/j_3>3$ on the mass interval. The role of $d$ is to vary the slope affinely with the pressure, rather than requiring the same tangent for each radial test.

Use radial polynomials $Y=Y_0-k(b-b_0)$ and $\eta$ in $s$. Let $d$ interpolate linearly from $d_0$ to $d_1$ on each strip. Coefficients below are ascending, divide each row by $10^{11}$; the rows give $Y_0,\eta,(k,d_0,d_1)$ respectively. Here $k\ge0$ and $\eta$ need not have a fixed sign.

```
I:
  (338265844, 27141046718, 7653386434, -38191998929, -22771747856, 13869023623, 36679784708, 78679587909, -156340393631, -71477346519, 322897630447, -281520520560, 106175938593, -15232825296)
  (538096337, 2478620671, 2584840284, -3856973998, 5406472077, 9168096319, -82641443011, 78141777800, 175757029652, -457219053815, 440873685028, -219484350556, 56146673939, -5846545300)
  (2754827311, 59030411591, 60265099848)
II:
  (164191092, 27619955229, 7972756129, -38940689516, -22374235653, 25927335155, 36827146955, -1500580877, -77357878858, 37362662848, 77833677425, -107170893528, 51079636995, -8723428278)
  (293058167, 2134439718, 3246564440, -3661018484, -376972669, 2537930311, -35030749708, 66028699320, 23510662116, -193463222665, 241707438703, -141840070147, 41254510758, -4787957681)
  (7599054905, 60786749469, 63875000000)
```

The radial divergence $M(f)=[1-bu+(1-5/t)u^2]f-G f'/r$ uses a prime for the physical $r$ derivative. By integration of the negative Gaussian divergence of $(Y+(r-u)\eta) X/L$, the last three terms of
\[
\begin{aligned}
 Q_K={}&L-pu+duW+\tau\{10u(2\phi W-W^2)-20\omega u(\phi-W)-t\phi'^2 J_3(u)\}\\
 &+M(Y)+(r-u)M(\eta)+\eta G[K(u-b)-1/r]
\end{aligned}
\]
have zero average after division by $L$ if $K=A(X,X)/(GH)$ for $A=d\nu$ (choose any $K$ where $GH=0$). Indeed $\nabla u=AX$. By convexity $0\le K\le1$. Here the T92 cubic majorant is
\[
 J_3(u)=G/u+\frac{r(u-h)(r-u)(u-z)^2}{h z^2 u},\qquad z=2.35.
\]
It dominates $G/u$ and its pole at zero cancels. Thus the preceding inequalities imply $E[\min_{K=0,1}Q_K/L]<0$. The scalar sign below contradicts this.

### 2. Scalar inequality

It suffices to use $K=0,1$, $\omega=0,.010$ by affinity. For each $b=b_0,b_1$ subtract $ku(b_1-b_0)^2/4$ from $Q_K$. This pays the interpolation error since $ku$ is exactly the quadratic pressure coefficient.

For $y=2,\ldots,9$, take the nonempty intersections $[l,w]=[y-.5,y+.5]\cap[h,M]$. Approximate $g=\sqrt{2/\pi}\exp(-r^2/2)/3$ by
\[
 g_*=\sum_{j=0}^{19}c_j(r-y)^j,\qquad j c_j=-yc_{j-1}-c_{j-2},\quad c_{-1}=0.
\]
Use the following initial data in order $y,10^{23}c_0,10^{19}f_0$.

```
2 3599397767545870130038 4505840486472197674
3 295456560795867145040 8909358420502276387
4 8922015050992356785 9931559260775795690
5 99114634315619847 9998606662088143738
6 405058856654886 9999990501891001375
7 608981360558 9999999977807482225
8 336818072 9999999999981934109
9 68532 9999999999999994817
```

Both seeds differ from $g(y),F_5(y)$ respectively by less than one last unit. To check, use the exponential series through indices 240 and 241, also after integrating $r^4g$ from zero; square the bounds for $\sqrt{2/\pi}$, e.g. taking $\pi$ from Machin's formula with the arctangent series through degree 69 and the next term. Use
\[
 L_*=r^5 g_*,\qquad W_*= f_0-a+\int_y^r x^4 g_*(x)\,dx.
\]
The uniform error in $g$ is below $10^{-16}$ by $.267\cdot19!!\, 2^{-20}/20!$ (Gaussian characteristic function) plus $10^{-23}\exp(9/2+1/8)$ (seed propagation). Thus $|L_*-L|<10^{-11}$, $|W_*-W|<10^{-12}$. Since $|s|<2$, $|\phi|<32$, $|W|\le1$ and $u\le8.6$, this changes $Q_K$ by less than $10^{-8}$.

In the remaining check use $Q_*$ equal to $Q_K$ with these replacements, **minus**
\[
 ku(b_1-b_0)^2/4+.00002 .
\]
Let $J=D^{14}$. Denote by $B_i$ the Bernstein row of degree 68 on the cell:
\[
 B_i(P)=\sum_{j=0}^i \frac{\binom ij}{\binom{68}j}[x^j]P(l+(w-l)x).
\]
Expand
\[
 A+B\xi+C\xi^2+E_1\xi^3=
 \frac{B_i[tJ(1+\xi)^3 Q_*(r,(h+r\xi)/(1+\xi))]}{B_i(tJ)}.
\]
The denominator is positive as the Bernstein expansion of a product of positive affine factors. Degree 68 suffices: the largest radial degree from $W_*^2$ is $2+14+1+48=65$, and $D^{14}$ clears $\phi'^2$ and the derivatives of the two degree-13 polynomials. For direct expansion use
\[
 D^{j+1}f'=D(D^jf)'-jD^jf/3,\quad
 J_3(u)=\frac{r}{hz^2}\big[(r+h)z^2+2hrz-(z^2+2z(r+h)+rh)u+(r+h+2z)u^2-u^3\big]-u.
\]
The following strict lower bounds result by the displayed finite coefficient sums. Test the discriminant column only when $\min(B,C)<0$.

| strip | $A$ | $E_1$ | $-\Delta$ where needed |
|---|---:|---:|---:|
| I | .000281 | .000281 | $3.197\cdot10^{-11}$ |
| II | .0000383 | .000101 | $1.127\cdot10^{-13}$ |

Here $\Delta=B^2 C^2-4AC^3-4B^3 E_1+18ABCE_1-27A^2E_1^2$. As in V61, each cubic is positive for $\xi\ge0$ either termwise or because its only real root is negative. At the upper endpoint use $E_1>0$. Bernstein reconstruction, the approximation budget and interpolation give $Q_K>10^{-5}$ for all $h\le u\le r\le M$. This proves the stated rank-five obstruction.

This is a geometric comparison with an explicit scalar coefficient certificate (4,416 and 3,864 cubic rows). It is not an enumeration of sets or an assertion that a lower bound in every rank follows.