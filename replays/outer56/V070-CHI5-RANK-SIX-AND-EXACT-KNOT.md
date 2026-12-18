# V070. Removing rank six against the five-ball, with the round knot retained

**Scope.** Let a smooth compact centrally symmetric convex stationary core in $\mathbb R^6$ be ordinarily even volume-stable for Gaussian perimeter at fixed Gaussian mass. Write $m,P$ for its Gaussian probability mass and perimeter, $x=r\vartheta$, $u=x\cdot\nu$ with outward normal $\nu$, $A=d\nu$, $H=\operatorname{tr}A=u-b$. Write $j_i,\rho_i,F_i,r_i,b_i$ as in G87: $j_i(m)=\rho_i(r_i(m)),\ r_i=F_i^{-1}$ for $\chi_i$, $b_i(m)=r_i(m)-(i-1)/r_i(m)$. Suppose
\[
  a=\tau_{56}\le m\le\tau_{45},\qquad P=j_5(m),\qquad 0<b\le b_5(m).
\]
Then the only possibility is the centered six-ball of mass $a$. This excludes just the **convex effective-rank-six contact**. It needs no free-line tests; it does not force convexity of general fixed-ambient contacts. The proof uses S59, S80, R97–98, R101a, R103–104, R107, R110, the crossing facts of G87, and an extensive exact scalar certificate. It is not a computer-free full profile proof.

## 1. First-order contact, normalization and apertures

Set
\[
 n=6,\quad d=5,\quad R=r_6(a),\quad p=\rho_6(R),\quad \beta=R-5/R,
 \quad \sigma=.46360779,\quad \omega=m-a.
\]
G87 and the knot check below give $\beta>.4492,\ .54352303<p<.543524,\ b_5(a)>\sigma+10^{-9}$, $0\le\omega<.0115$. S59's increasing exterior hazard implies $b\ge\beta$: indeed $j_5(m)/(1-m)$ increases and at $a$ equals the six-ball hazard at $\beta$. The upper pressure is below $.502$. Since $3<-j_5''=(1+4/r_5^2)/j_5<3.50$ on this arc, we have
\[
 P\le p-(\sigma+10^{-9})\omega-\tfrac32\omega^2.
 \tag{70.1}
\]
Use $t=r^2,\ G=t-u^2,\ X=x-u\nu,\ q=\mathrm{tr}A^2$, E the normalized Gaussian boundary expectation and $E_0$ angular probability. Put
\[
 g(r)=e^{-r^2/2}/8,\quad L=r^6g(r),\quad W=F_6(r)-a
 =(R^4+4R^2+8)g(R)-(t^2+4t+8)g(r).
\]
Thus $E_0 f=P E[uf/L]$, $E_0 W=\omega$, $|\nabla_0r|^2=tG/u^2$.

Use R103 for $r<11.3$, R104 then R110 for $u\ge h$ in the following rows. The third row may use R110's stronger bound. The column $\omega_0$ rounds $.285(b_0-.46361)_+$ down to five places and is a lower bound for $\omega$ since $b\le b_5(m)$, $b_5(a)<.46361$ and $b_5'<3.50$.

    row   b₀     b₁      h     ω₀
     1    β      .460   1.99   0
     2   .460    .470   1.91   0
     3   .470    .480   1.91   .00182
     4   .480    .490   1.90   .00467
     5   .490    .496   1.89   .00752
     6   .496    .502   1.89   .00923

## 2. A spherical gauge priced by departure from the knot sphere

Write $T=E x\nu^\top$, $N=E\nu\nu^\top$, $U=Eu$, $B=T^{-1/2}NT^{-1/2}$. Let $\zeta=.69$ and use the superscript $\circ$ for trace-free part. R107 gives
\[
 \|(T-\zeta N)^\circ\|_F^2\le .057 E[G+(u-R)^2]. \tag{70.2}
\]
Here is the check, to make explicit both the vanishing and the stability used. S80 applies with **ordinary** stability. Put $D=(1-Eq)/b,\ \eta_*=(R-\zeta)/(R^2-bR+1),\ c=(\zeta+\eta_*)/R$. The Loewner bounds for $T$ as functions of $B$ are $l=(D+2/b-2z)^{-1}$ and $g_*=z/(1-bz+z^2)$, for eigenvalue z. Thus $3z+1/z\le b+2/b+D\le b_0+[3-(h-b_1)^2/5]/b_0$, using $q\ge(u-b)^2/5$. All rows consequently have $.18<z<1.852$. In a B eigenbasis put $k_i=1-\zeta z_i$. The upper bound for $\operatorname{tr}(T-\zeta N)^2=\sum k_i k_j T_{ij}^2$ obtained by replacing k by $|k|$ and interpolating between diagonal Loewner bounds for $|k|^{1/2}T|k|^{1/2}$ is $\sum k_i^2[(l_i+g_{*i})T_{ii}-l_i g_{*i}]$, by nonnegative trace of the product of two PSD differences. To bound $\|T-\zeta N-\eta_* I\|_F^2$ therefore compare $(y(1-\zeta z)-\eta_*)^2$ with
\[
 .057\,\{1-(2R-b)y+(R^2-1)zy\},\qquad y=l,\ g_* .
\]
For $y=g_*$ the expression in braces is $(1-Rz)^2/(1-bz+z^2)$ and the ratio after cancellation is $(cz-\eta_*)^2/(1-bz+z^2)$. It suffices to check its two z endpoints because its derivative has sign $cz-\eta_*$ (both $2\eta_*-bc,2c-b\eta_*$ positive). At $.18$ and $1.852$ the bounds are respectively $.056761,.055934$, taking $b=.502$ in the denominator and, since both z are below R, taking $\eta_*$ respectively at $b=.502,.4492$ for the numerator. For $y=l$, the comparison is a convex inequality in l since zl is affine in l, and at the two feasible interval endpoints $l=g_*$. Sum the comparison, using $\mathrm{tr}(TB)=1$ and $E t=d+bU$, giving (70.2). The factor $G+(u-R)^2$ is essential: a fixed positive price cannot certify the tied sphere.

For radial $\phi,\Psi,\psi$ specified below and  $\alpha>0,\lambda>1$, set
\[
 f=(1-b\zeta)(W-L/n+Rp/n)-\zeta(tL/u-R^2p)/n,\quad
 \mu=.70,\qquad C=\begin{cases}\phi'(R)/p&\text{row 1},\\1&\text{otherwise}.\end{cases}
\]
By R97 the degree-two spherical harmonic projection of f has squared norm $(n+2)P^2\|(T-\zeta N)^\circ\|^2/(2n)$. For $Z=\phi-\alpha f$, R101a gives
\[
 \|\Pi_2 Z\|^2\le E_0\left[
 \frac{(Z+2n\Psi+\mathcal D\psi)^2}{1-\mu}
 +\frac{2ntG}{\mu u^2}(u\psi-\Psi')^2\right],\qquad
 \mathcal D\psi=r\psi(du-tH)+(G/u)(2r\psi+t\psi').
\]
Indeed $u\psi\nabla_0r$ has divergence $\mathcal D\psi$ by radial projection. For a unit degree-two harmonic Y integrate $(Z+2n\Psi+\mathcal D\psi)Y+(u\psi-\Psi')\nabla_0r\cdot\nabla_0Y$: the corrections cancel by parts; apply weighted Cauchy and $\|\nabla_0Y\|^2=2n$.

Put $z_*=2.42$. The following is a cubic majorant after multiplication by u:
\[
\begin{aligned}
 J_3&=G/u+r(u-h)(r-u)(u-z_*)^2/(hz_*^2u),\\
 A_0&=\phi-\alpha[(1-b\zeta)(W-L/n+Rp/n)+\zeta R^2p/n]+2n\Psi
       +r\psi(du-tH)-u(2r\psi+t\psi'),\\
 C_0&=\alpha\zeta L/n+2r\psi+t\psi',\\
 \mathcal R&=\frac{u A_0^2+2t A_0 C_0+t C_0^2(u+J_3)}{1-\mu}
 +\frac{2nt}{\mu}\{G(u\psi^2-2\psi\Psi')+J_3(\Psi')^2\}.
\end{aligned}
\]
In fact $A_0+t C_0/u=Z+2n\Psi+\mathcal D\psi$, and $J_3\ge G/u$. Therefore, with
\[
\begin{aligned}
 B_0&=\lambda\alpha^2\, .543524\,(n+4)\, .057/(4n),\\
 \mathcal A={}&u\{2\phi W-W^2-2\omega(\phi-CW)\}
 -\frac{t(\phi')^2J_3}{4(n+2)}
 -\frac{(n+4)\lambda}{2(n+2)(\lambda-1)}\mathcal R
 -L B_0\{G+(u-R)^2\},
\end{aligned}
\]
we obtain $P E[\mathcal A/L]\le (2C-1)\omega^2$. To see this, the angular expectation of the braces on the first line of $\mathcal A$ is at most $\operatorname{Var}_0\phi+(2C-1)\omega^2$ by $\operatorname{Var}_0(\phi-W)\ge0$. The even spherical spectrum gives
$\operatorname{Var}_0\phi\le E_0|\nabla_0\phi|^2/[4(n+2)]+(n+4)\|\Pi_2\phi\|^2/[2(n+2)]$.
Use $\|\Pi_2\phi\|^2\le\lambda\alpha^2\|\Pi_2 f\|^2+\lambda\|\Pi_2 Z\|^2/(\lambda-1)$ and (70.2).

## 3. Radial comparison, dual pressure shift and anchor cancellation

The [companion exact replay](V070-chi5-rank-6-replay.py) defines six rows with 25 and 56 integer parameters. Use these integers as exact data, respectively divided by $10^{12},10^{16}$, and write the resulting arrays $a_i,c_i$ starting with index zero. Write $[e_i](s)=\sum e_i s^i$ (for a subarray start over at degree zero), and set
\[
\begin{gathered}
 s=\frac{4(r-R)}{r+3},\quad
 \phi=s[a_0,\ldots,a_8],\quad
 \psi=[a_{16},\ldots,a_{22}],\\
 \Psi=s[a_9,\ldots,a_{15}]-R^3(b-\beta)a_{16}/(2n),\quad
 \alpha=a_{23},\quad\lambda=a_{24},\\
 Y=[c_0,\ldots,c_{14}],\quad \eta=[c_{15},\ldots,c_{29}],\quad
 v=[c_{30},\ldots,c_{40}],\quad w=[c_{41},\ldots,c_{52}],\quad\theta=c_{55},\\
 d_b=\begin{cases}
  \beta+(b-\beta)Y'(R)/p &\text{row 1},\\
  b+c_{54}+(b-\beta)c_{53}&\text{rows 2–6}.
 \end{cases}
\end{gathered}
\]
All primes here are with respect to r. In row 1, $Y(R)=v(R)=v'(R)=0$, $.34<Y'(R)/p<.35$, $.96<C<.97$, and $d_b<\sigma$. In all rows $0<\theta<1$, $2<\lambda<20$, $0<\alpha<.2$.

Put $M(f)=[1-bu+(1-n/t)u^2]f-Gf'/r$, $\delta=(b_1-b_0)^2/4$ and
\[
 {\cal K}=\{(0,1/4),(1/20,9/40),(3/20,1/5),(1,1/5)\}.
\]
For each $(K,\ell)\in{\cal K}$ define
\[
\begin{aligned}
 Q={}&L-pu + d_bu W+u(\sigma-d_b)\omega
         +(\tfrac32-\theta)u(2\omega_0\omega-\omega_0^2)\\
 &+M(Y)+(r-u)M(\eta)+(r-u)^2M(w)
       +(\eta+2(r-u)w)G(KH-1/r)\\
 &+L\{v(\ell u H^2-H)-v'KHG/r\}+\theta\mathcal A.
\end{aligned}
\]
Then
\[
 E\left[\min_{\cal K} Q/L\right]\le -10^{-9}\omega/P . \tag{70.3}
\]
Indeed, the first line times $P/L$ integrates to $P-p+\sigma\omega+(\tfrac32-\theta)(2\omega_0\omega-\omega_0^2)$. The angular cost after the same conversion is at most $\theta(2C-1)\omega^2\le\theta\omega^2$. Apply (70.1) and $2\omega_0\omega-\omega_0^2\le\omega^2$. No sign of $d_b$ is required: $u(W-\omega)$ is exactly centered after division by L.

For the second line take $K=A(X,X)/(HG)$ where defined; the line equals
$-L\operatorname{div}_\gamma[(Y+(r-u)\eta+(r-u)^2w)X/L]$ on the boundary. For the third line integrate the intrinsic Gaussian drift $D_\Sigma u=H-uq$ against v, using $\nabla_\Sigma u=AX$, to give $E[v(uq-H)-v'KHG/r]=0$. The scalar proof below gives $v\ge0$. Now $0\le K\le1$ and $q/H^2\ge K^2+(1-K)^2/4$ by Cauchy. The tangents of this parabola at $0,.1,.2$ have upper envelope with the four displayed vertices. Thus minimizing at those vertices gives a lower bound, including by continuity when $G=0$.

It suffices to test the pressure and mass endpoints using the corrected expression $Q_c=Q-\delta L v\ell u$. Indeed the only positive quadratic coefficient in b is $L v\ell u$, and its chord error is bounded by the subtraction; the rest is affine or concave (the angular square has negative sign). At either pressure endpoint the expression is affine in $\omega$. In row 1 a crucial cancellation holds at **every** b. On $u=r=R$ discard temporarily the nonnegative term $u(\sigma-d_b)\omega$. The rest of $Q_c(r,r)$ vanishes to order two: $L-pu+d_buW$ has derivative $Rp(d_b-\beta)$ and $M(Y)$ has derivative $R(\beta-b)Y'(R)$. The pressure-dependent constant in $\Psi$ exactly cancels $\mathcal D\psi(R,R)=R^3(b-\beta)a_{16}$, the f shift gives $f(R,R)=0$, and $\phi-CW$ has zero first derivative there. The angular gradient, squared terms, price and v contribution also vanish to second order. The proof must preserve this double zero, because the tied sphere is real.

## 4. Exact scalar certificate

For $R_0=2.47197185377463640493643421284834430838698477372$ we have $R_0<R<R_0+10^{-47}$. One check: at $y=R_0+i\,10^{-47}$ for $i=0,1$, bracket $F_5^{-1}(F_6(y))$ within $10^{-53}$ on each side of
\[
 2.24519234720487823183252158066144533738979920684029865+i\,10^{-47}.
\]
The two CDF gaps have opposite signs of magnitude above $5\cdot10^{-54}$. For the bracketed arguments $\rho_6(y)-\rho_5$ lies respectively in $(-2.49,-2.48)$ and $(5.29,5.30)$ times $10^{-50}$. These signs follow by the exponential Taylor sums through indices 117 and 118, integrating termwise for the CDF, enclosing $\pi$ within $10^{-68}$ by the Machin formula with 52 alternating terms at $1/5$ and $1/239$. The given crossing and b bounds follow.

In the replay substitute $R_0$ for R, recomputing $\beta$ including the initial pressure endpoint, and use $p=R_0^5g_0(R_0)$. At a seed y let $g_0(y)$ be the degree-117 (if $y\le3$) or degree-445 (otherwise) exponential sum at $-y^2/2$, divided by eight and rounded to the nearest $10^{-65}$. Generate the polynomial $g_*$ by
\[
 g_1=-yg_0,\qquad g_j=(-yg_{j-1}-g_{j-2})/j,\quad
 g_*=\sum_{j=0}^{35}g_j(r-y)^j .
\]
For speed at $y=R_0$ only, round down the monomial coefficients in r of $g_*$ to multiples of $10^{-94}$, restoring value and derivative at $R_0$ by adding the first-order Taylor polynomial of the lost terms there. In L and W use $g_*(r)$ and $g_0(R_0)$ in place of $g(r)$ and $g(R)$.

In row 1 start with directed cells $[R_0,h]$ and $[R_0,2.5]$, both seeded at $R_0$; in other rows start with $[h,2.5]$ seeded at 2. Then use $[y-.5,\min(y+.5,11.3)]$ at integer seeds $y=3,\ldots,11$. Halve each cell for the following signs. First, v is nonnegative: the degree-112 Bernstein coefficients in r of $(r+3)^{20}(v-10^{-5})$ are positive, using $v/s^2$ in place of v in row 1. Next define $T=(r-R_0)^2+r-u$ in row 1 and 1 otherwise. Write $u=r-j(r-h)$, $0\le j\le1$, and form
\[
 t(r+3)^{20}(Q_c-10^{-6}T).
\]
After the seed substitutions this is polynomial of bidegree at most $(112,4)$ in $(r,j)$. Check nonnegative Bernstein coefficients by successive subdivision, as follows.

* Take the Bernstein coefficients on each directed half-cell in r at the five j arguments $0,1,2,3,4$. The grid recurrence in the replay amounts to evaluating each monomial $x^k$ on endpoints $l,m$ by the coefficient of $z^k$ in $(1+lz)^{112-i}(1+mz)^i$ divided by $\binom{112}k$ at index i. All these conversion factors are nonnegative. Floor to multiples of $10^{-160}$ for both monomial coefficients and grid factors, using the grid upper rounding for negative multipliers. Obtain upper bounds by negation. Apply 144 times the degree-four Bernstein conversion matrix for j, taking lower bounds with its positive entries and upper bounds with its negative entries:
\[
 \begin{pmatrix}144&0&0&0&0\\69&144&-108&48&-9\\29&184&-102&40&-7\\9&174&-54&18&-3\\0&144&0&0&0\end{pmatrix}.
\]
* In row 1 at $\omega=0$ and the first halves starting at $R_0$, the zeroth j coefficients of r indices 0,1 are exactly zero by the double-zero cancellation; substitute those zeros. Bisect remaining inconclusive quartics in j by de Casteljau, rounding averages downward in the common integer scale. If needed bisect the entire r block once more and restart the quartic checks.

The companion [exact output](V070-chi5-rank-6-replay.out) gives row counts $39776,36160,36160,36160,36160,36160$ before adaptive halving. All signs pass; maximum extra r depth one, maximum j depth seven. No discretization of admissible surfaces or acceptance based on floating-point tolerances occurs. The large coefficient verification is nevertheless a substantive computer-assisted part of this proof.

## 5. Error transfer and equality

Here are conservative bounds for transferring the scalar check. The Gaussian characteristic function gives $|g^{(36)}|\le35!!/8$, so the Taylor error at distance at most $1/2$ is below $1.1\cdot10^{-33}$ and, on the two directed knot cells, below $4.4\cdot10^{-33}(r-R_0)^2$. The initial seed errors are below $10^{-64}$ by the alternating remainders, propagated by at most $e^{11/2+1/8}$ using the absolute Taylor sum. At $y=R_0$ propagate the scalar seed error using the analytic reference $g_0(R_0)e^{(R_0^2-r^2)/2}$ instead, so value and first derivative are exact there; the optional power coefficient rounding contributes under $10^{-70}(r-R_0)^2$ by a second-derivative bound on $[1.99,2.5]$. Consequently the L and W perturbations relative to this common analytic reference are each below $10^{-26}$, and below $10^{-26}(r-R_0)^2$ in the two knot cells. In the other row-1 cells $|r-R_0|>.028$. Direct differentiation of $Q_c$ in L and W bounds their combined sensitivity by $10^{16}$: $|s|<2.5,\ |s'|<1$, all c entries below 4 in absolute value, all angular function coefficients below 1, $|v|<10^5$, $|\phi|<10^4$, $|\Psi|,|\psi|<2000$, $|\psi'|<10^4$, $|A_0|<10^8,\ |C_0|<2\cdot10^6,\ |J_3|<10^4$. In fact the resulting error is below $2\cdot10^{-7}T$ even off the knot cells.

Finally put $\kappa=(R-h)/(R_0-h)$, $r=h+\kappa(r_0-h)$, $u=h+\kappa(u_0-h)$, so $\kappa-1<3\cdot10^{-47}$ and $h\le u_0\le r_0\le11.3$. Vary $\kappa$ from 1, replacing R by $h+\kappa(R_0-h)$ everywhere, and vary the independent normalization $g(R)$ from $g_0(R_0)$ to its true value (difference below $10^{-46}$); use $g(r)=g(R)e^{(R^2-r^2)/2}$ throughout. Keep the pressure endpoint index fixed so the first endpoint varies with $\beta$. For row 1 subtract the term $(\sigma-d_b)\omega u$ during comparison. The remainder on $u_0=r_0$ vanishes with its first derivative at $r_0=R_0$ for every intermediate parameter, so the same holds for its parameter derivatives.

For detail, on complex polydisks of radius $.0005$ in $\kappa,g(R),r_0,u_0$ (also on the diagonal in $r_0=u_0$), the expressions are analytic with absolute value below $10^{26}$. Indeed $\Re r,\Re u>1.8,\ |r|,|u|<12,\ |s|<2.5,\ |s'|<1$, $|p|>.45$, $|L|,|W|<10$ by the explicit Gaussian formulas using $|\Im r|<.01$; coefficient bounds as above give $|Y|,|\eta|<10^7$, $|Y'|,|\eta'|<10^8$, $|w|,|w'|<10^7$ and angular square terms below $10^{24}$. Cauchy's inequalities bound the mixed parameter/normal derivative by $4\cdot10^{32}$, and the mixed parameter/twice-diagonal derivative by $1.6\cdot10^{36}$. Thus in row 1 the error in the remainder is below $10^{-9}[(r_0-R_0)^2+r_0-u_0]$ by first comparing to the diagonal and then integrating twice along it. The subtracted term changes by less than $10^{-12}\omega u$, paid by (70.3). In other rows the direct parameter derivative suffices. It follows after endpoint interpolation that (70.3) forces $\omega=0$ and $r_0=R_0=u_0$ everywhere, hence precisely the centered ball of mass a. This proves the stated rank-six result.

**Independent audit.** Geometry and Rank independently performed exact signed Bernstein conversions on all six strips (Geometry and Rank took the signed conversion before rounding), and the coordinator reproduced the corrected directed-interval implementation and checked the proof interfaces, including the double-zero transfer. The [directed exact-knot replay](V070-independent-directed-knot-replay.py) independently certifies the true (R) strictly between (R_0) and (R_0+10^{-47}), with [its output](V070-independent-directed-knot-replay.out). The sharper support rows are [R110](R110-CHI5-SHARP-SHORT-SUPPORT.md). This is internal mathematical and exact-arithmetic review, not external verification.
