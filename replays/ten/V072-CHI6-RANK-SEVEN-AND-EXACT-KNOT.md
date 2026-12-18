# V072. Against the six-ball: a support-sensitive angular gauge removes rank seven

**Scope.** Use the conventions and contact hypotheses of V70, now with $n=7,d=6$. In detail: let a smooth compact centrally symmetric convex stationary core in $\mathbb R^7$ be ordinarily even volume-stable for Gaussian perimeter at fixed Gaussian mass. Let $A=d\nu$, $u=x\cdot\nu$ with outward normal, $H=\mathrm{tr}A=u-b$, $m$ its Gaussian mass and P its Gaussian perimeter. Assume
\[
 a=\tau_{67}\le m\le\tau_{56},\qquad P=j_6(m),\qquad 0<b\le b_6(m).
\]
Then it is the centered seven-ball of mass a. This excludes a **convex rank-seven contact** only, not arbitrary fixed-ambient competitors. No free-line tests are used. Inputs are the V70 divergence and spectral calculation (S59, S80, R97, R101a, R107), V71, R111–112, R114 and the rank crossings as in G097. The support-dependent angular witness in V71 permits a common comparison across the first pressure strip including the tied ball. The proof also uses a substantial exact scalar certificate; it is not a computer-free proof of the conjecture.

## 1. Normalization, contact, and spectral price

Write $R=r_7(a)$, $p=j_7(a)=\rho_7(R)$, $\beta=R-6/R$, $\omega=m-a$, $\sigma=.42130842$. G097 and the knot enclosure below give
\[
 .41033<\beta<.41034,\quad .547166<p<.547167,\quad
 \sigma+10^{-9}<b_6(a)<.42131,\quad 0\le\omega<.00838 .
\]
By S59's increasing exterior hazard as in V70, $b\ge\beta$; $b\le b_6(\tau_{56})<.44930$. Here $3<-j_6''=b_6'=(1+5/r_6^2)/j_6<3.50$, so
\[
 P\le p-(\sigma+10^{-9})\omega-\tfrac32\omega^2.
 \tag{72.1}
\]
With $t=r^2,\ r=|x|,\ X=x-u\nu,\ G=t-u^2,\ q=\mathrm{tr} A^2$ put
\[
 g(r)=\sqrt{2/\pi}\,e^{-r^2/2}/15,\quad L=r^7g,\quad
 W=F_7(r)-a=\int_R^r y^6g(y)\,dy .
\]
As before $E_0 f=P E[uf/L]$, for angular probability $E_0$ and normalized Gaussian boundary expectation E. In particular $E_0 W=\omega$.

Use R111 for $r\le13.3$, R112 and R114 for $u\ge h$ (the pressure refinement in R114 gives $2.004$ through $.44$ and $1.96$ through $.45$). Here $.92264\le P/m\le.942224$, by monotonicity and the knot checks. The last column rounds $.285(b_0-.42131)_+$ down to five places, hence is a lower bound for $\omega$.

    row    b₀       b₁       h      ω₀
     1      β       .43      2      0
     2     .43      .44      2      .00247
     3     .44      .44930   1.96   .00532

Let $\zeta=.70$. With $T=E x\nu^\top,N=E\nu\nu^\top$ the R107 bound used here is
\[
 \|(T-\zeta N)^\circ\|_F^2\le .053 E[G+(u-R)^2]. \tag{72.2}
\]
For detail apply V70 §2: for z an eigenvalue of $T^{-1/2}NT^{-1/2}$, $3z+1/z\le b_0+[3-(h-b_1)^2/6]/b_0<6.603$ on the auxiliary strips beginning at $.4103,.42,.43,.44$ and ending at $.42,.43,.44,.45$, with h respectively $2.08,2,2,1.96$. The first bound uses R112. Thus $.163<z<2.045$. For $\eta_*=(R-\zeta)/(R^2-bR+1),\ c=(\zeta+\eta_*)/R$, the ratio $(cz-\eta_*)^2/(1-bz+z^2)$ is bounded by its endpoint maximum because $2\eta_*-bc,2c-b\eta_*$ are positive. The endpoint bounds are $.052869,.052364$, taking $.45$ for b in the denominator and respectively $.45,.4103$ in the numerator. The same diagonal Loewner chord argument as in (70.2) proves (72.2). This price vanishes at the tied sphere.

## 2. V71 and the supporting comparison

Take $K=A(X,X)/(HG)$ where defined, with arbitrary $K\in[0,1]$ otherwise; all terms depending on K then drop out of the unrelaxed identities. Define
\[
 f=(1-b\zeta)(W-L/7+Rp/7)-\zeta(tL/u-R^2p)/7,\qquad
 \mu=.70.
\]
Use V71's $\mathcal G,\mathcal D$ with $Z=\phi-\alpha f$. Define
\[
\begin{aligned}
 u\mathcal A={}&u^2\{2\phi W-W^2-2\omega(\phi-CW)\}
 -\mathcal G(\phi_r,\phi_u)/36\\
 &-\frac{11\lambda}{18(\lambda-1)}
 \left\{\frac{\mathcal D^2}{1-\mu}+
           \frac{14}{\mu}\mathcal G(\Psi_r-u\psi,\Psi_u)\right\}
 -u L\frac{11}{28}\lambda\alpha^2\, .547167\cdot .053\{G+(u-R)^2\}.
\end{aligned}
\]
Then $P E[\mathcal A/L]\le(2C-1)\omega^2$. Indeed use the even angular spectrum
$\operatorname{Var}_0\phi\le E_0|\nabla_0\phi|^2/36+(11/18)\|\Pi_2\phi\|^2$,
$\|\Pi_2\phi\|^2\le \lambda\alpha^2\|\Pi_2 f\|^2+\lambda\|\Pi_2 Z\|^2/(\lambda-1)$, R97's $\|\Pi_2 f\|^2=(9/14)P^2\|(T-\zeta N)^\circ\|^2$, (72.2), and V71's support-sensitive bound for $\Pi_2 Z$. As in V70, the first braces have angular expectation at most $\operatorname{Var}_0\phi+(2C-1)\omega^2$. Notice the extra u is used only to clear the denominator in pointwise verification.

The [companion exact replay](V072-chi6-rank-7-replay.py) specifies exact integer arrays of lengths 43 and 58. Divide by $10^{12},10^{17}$ respectively to obtain $a_i,c_i$, indexed from zero. Write $[a_i:\!a_j]$ for $a_i+a_{i+1}s+\cdots+a_j s^{j-i}$ and similarly for c. Set
\[
\begin{aligned}
 s&=4(r-R)/(r+3),\qquad e=1-s/4,\\
 \phi&=s[a_0:\!a_8]+(r-u)e^3[a_{23}:\!a_{28}],\\
 \Psi&=s[a_9:\!a_{15}]-R^3(b-\beta)a_{16}/14+(r-u)e^4[a_{29}:\!a_{34}],\\
 \psi&=e^5[a_{16}:\!a_{22}]+(r-u)e^6[a_{35}:\!a_{40}],\\
 \alpha&=a_{41},\qquad\lambda=a_{42},\qquad
 C=\begin{cases}4a_0/((R+3)p)&\text{row 1},\\1&\text{otherwise},\end{cases}\\
 Y&=[c_0:\!c_{15}],\qquad \eta=[c_{16}:\!c_{31}],\qquad
 v=[c_{32}:\!c_{42}],\qquad w=[c_{43}:\!c_{54}],\qquad \theta=c_{57},\\
 d_b&=\begin{cases}\beta+(b-\beta)Y'(R)/p&\text{row 1},\\
 b+c_{56}+(b-\beta)c_{55}&\text{otherwise}.\end{cases}
\end{aligned}
\]
Here $0<\theta<1,\ 0<2C-1<1.3,\ 2<\lambda<13,\ 0<\alpha<.15$. In row 1, $Y(R)=v(R)=v'(R)=0$, $.35<Y'(R)/p<.36$, $d_b<\sigma$.

Let $M(F)=[1-bu+(1-n/t)u^2]F-GF'/r$ for a radial F. Define
\[
\begin{aligned}
 Q={}&L-pu+d_bu W+(\sigma-d_b)u\omega+(\tfrac32-\theta)u(2\omega_0\omega-\omega_0^2)\\
 &+M(Y)+(r-u)M(\eta)+(r-u)^2M(w)
      +(\eta+2(r-u)w)G(KH-1/r)\\
 &+L\{v(\ell u H^2-H)-v'KHG/r\}+\theta\mathcal A,\\
 {\cal K}={}&\{(0,1/5),(1/24,11/60),(1/8,1/6),(1,1/6)\}.
\end{aligned}
\]
Exactly as in (70.3),
\[
 E[\min_{(K,\ell)\in{\cal K}} Q/L]\le -10^{-9}\omega/P. \tag{72.3}
\]
Indeed, the first line times $P/L$ integrates to $P-p+\sigma\omega+(\tfrac32-\theta)(2\omega_0\omega-\omega_0^2)$. In row 1, $\omega_0=0$ and $\theta(2C-1)<1.3<1.5$; in the other rows $C=1$. Thus (72.1) pays for the angular cost. The second line integrates to zero after division by L by tangential divergence, as does the third line without the angular term before replacing q by $\ell H^2$, by testing $D_\Sigma u=H-uq$ against v. Since $v\ge0$ and $q/H^2\ge K^2+(1-K)^2/5$, replace that quotient by the maximum of the tangents at $0,1/12,1/6$; the resulting expression is concave on each of the three linear segments in K by V71, giving the four vertices above. Where $G=0$ take $K=1/6$ or use the trace bound directly.

Finally use $Q_c=Q-\delta L v\ell u,\ \delta=(b_1-b_0)^2/4$. Testing $Q_c$ at the two b endpoints lower-bounds Q by chord interpolation since the only adverse quadratic coefficient in b is $L v\ell u$; the remainder is concave by V71. At fixed b the test is affine in $\omega$. In row 1 remove temporarily $(\sigma-d_b)u\omega$. The rest of $Q_c(r,r)$ has a double zero at R: $L-pu+d_buW$ has derivative $Rp(d_b-\beta)$ and $M(Y)$ has derivative $R(\beta-b)Y'(R)$. The $\Psi$ shift cancels $R^3(b-\beta)a_{16}$ in the divergence, $f(R,R)=0$, and $\phi(r,r)-CW$ has zero derivative at R. All remaining terms vanish to second order. This cancellation holds throughout the pressure interval.

## 3. Exact polynomial certificate

Set
\[
 R_0=2.6632324746840749427116409423039301655560370342176264.
\]
Then $R_0<R<R_0+10^{-52}$. A rational check: at $y_i=R_0+i10^{-52}$, $i=0,1$, bracket $F_6^{-1}(F_7(y_i))$ within $10^{-58}$ on each side of
\[
 2.45662286659260378492265241277359454716956191851699548779128+i10^{-52}.
\]
The opposing CDF gaps each exceed $5\cdot10^{-59}$ in magnitude. The two gaps $\rho_7(y_i)-\rho_6$ on these brackets lie in $(-3.18,-3.16)$ and $(2.83,2.84)$ times $10^{-55}$ respectively. Exponential Taylor sums to indices 139 and 140, integrated termwise for the CDF, suffice using Machin's formula with 75 alternating terms each at $1/5,1/239$ and squared comparison for the square root. The crossing and the bounds used above follow.

Use V72-replay's exact arrays. Substitute $R_0$ for R, recomputing $\beta$ including the first pressure endpoint; use $p=R_0^6g_0(R_0)$. At each seed y approximate $g(y),W(y)$ by
\[
 g_0(y)=c\sum_{j=0}^{N}\frac{(-y^2/2)^j}{j!},\qquad
 W_0(y)=c y^7\sum_{j=0}^{N}\frac{(-y^2/2)^j}{j!(7+2j)}-a_0^*,
\]
where $N=139$ for $y<4$ and 559 otherwise. Use the rational approximants to $\sqrt{2/\pi}/15$ and a denoted by "cf" and "anchor" in the replay, and round both results to the nearest $10^{-75}$, except set $W_0(R_0)=0$. From
\[
 g_1=-yg_0,\quad g_j=(-yg_{j-1}-g_{j-2})/j\quad(2\le j\le37)
\]
form $g_*=\sum_{j=0}^{37}g_j(r-y)^j$. For speed at $y=R_0$ only, floor the monomial coefficients in r to units $10^{-100}$, restoring value and derivative at $R_0$ by adding the linear Taylor polynomial of the discarded terms there. Use $L_*=r^7g_*(r)$ and $W_*=W_0+\int_y^r z^6g_*(z)dz$.

The directed radial cells in row 1 start with $[h,9/4],[R_0,9/4],[R_0,3],[3,7/2]$, with seeds respectively $2,R_0,R_0,3$. In rows 2–3 start with $[h,5/2],[5/2,7/2]$ seeded at 2 and 3. Then in all rows use $[y-.5,\min(y+.5,13.3)]$ with integer seeds $4,\ldots,13$. Verify the degree-128 radial Bernstein coefficients of $(r+3)^{24}(v-10^{-5})$ are nonnegative, using $v/s^2$ in row 1. Next let $u=r-j(r-h)$, $0\le j\le1$, and put $T_*=(r-R_0)^2+r-u$ in row 1 and 1 otherwise. For the pressure and mass-offset endpoints, and all four vertices, certify
\[
 t(r+3)^{24}u\,(Q_c-10^{-6}T_*)\ge0.
\]
The powers $t(r+3)^{24}$ clear denominators, leaving bidegree at most $(128,8)$ in r and j, with room in j by V71. Obtain its Bernstein coefficients and for each fixed radial index halve the j interval recursively until nonnegative. In the two directed cells starting at $R_0$ in row 1 with $\omega=0$, the first two radial coefficients at $j=0$ are exactly zero by the algebraic cancellation above.

For clarity, the replay evaluates first at j values $0,\ldots,8$ (integer extrapolation only, then exact interpolation). Floor each monomial coefficient in r in units $10^{-192}$. Transform the nine values by the integer-scaled Bernstein coefficients of the Lagrange basis in j; **add one unit before multiplying by any negative entry**. The radial transform for monomial $r^k$ on $[l,h']$ at index i is
\[
 [z^k](1+lz)^{128-i}(1+h'z)^i/\binom{128}{k}.
\]
It is positive for either orientation. Use this transform up to a common positive integer scale, or floor its entries in units $10^{-192}$ for the two $R_0$ cells and the v test (adding one unit for any negative multiplier). All halvings round down. Thus the signs are lower enclosures, apart from the proven structural zeros which are imposed exactly. The output reports zero failed blocks and no negative v test; per row the numbers of univariate j tests and largest halving depths are
\[
 (28896,3),\quad(24768,5),\quad(24768,4)
\]
with no further radial subdivision. These are finite coefficient checks on analytic inequalities, not enumerations of shapes, but the size of this certificate is an important limitation.

## 4. Transfer to the actual knot

First compare the polynomials to a common analytic reference with $R=R_0,\ g(r)=g_0(R_0)\exp((R_0^2-r^2)/2)$ and $W(r)=\int_{R_0}^r y^6g(y)\,dy$. The errors for c and $a_0^*$ are below $10^{-80}$ and $10^{-70}$ respectively; the analytic change from a to $F_7(R_0)$ is below $10^{-52}$. The alternating exponential tails in the seed formulas are below $10^{-120}$ before rounding. Seed errors in g are below $10^{-71}$ against the reference; W seeds differ by less than $10^{-51}$. Transporting a g seed error by the order-37 recurrence costs at most a factor $e^{13/2+1/8}$ on $|r-y|\le.5$ by the absolute generating series. The Fourier representation of the Gaussian bounds the 38th derivative by $.054\cdot37!!$, so the Taylor error is below $3.2\cdot10^{-36}$, or $1.3\cdot10^{-35}(r-R_0)^2$ on a knot cell. The monomial flooring with the value and slope restored adds less than $10^{-75}(r-R_0)^2$ there. Hence $L_*,W_*$ differ from the reference L,W by less than $10^{-27}$ each and less than $10^{-27}(r-R_0)^2$ on the knot cells. On all other row-1 cells $|r-R_0|>.33$.

For explicit margins the combined sensitivity of $Q_c$ to L,W is below $10^{18}$. Indeed $|s|<2.7,\ |s'|<1,\ |e|<1.2$, every polynomial coefficient has magnitude at most 1, the three angular fields are bounded by $6\cdot10^5$, their radial derivatives by $3\cdot10^6$, and their u derivatives by $45000$. Thus $|\mathcal D|<10^{13}$ with L,W derivatives below 10, while $|v|,|v'|<10^6$; the stated generous bound follows by differentiation. These errors cost below $10^{-8}T_*$.

Finally use $\kappa=(R-h)/(R_0-h)$, $r=h+\kappa(r_0-h),u=h+\kappa(u_0-h)$ so $h\le u_0\le r_0\le13.3$. Vary $\kappa$ from 1 and $g(R)$ from $g_0(R_0)$, each by less than $3\cdot10^{-52}$, recomputing $R=h+\kappa(R_0-h)$, $g(r)=g(R)e^{(R^2-r^2)/2}$, $W(r)=\int_R^r z^6g(z)dz$, and p and the dependent pressure endpoint. For row 1 remove the term $(\sigma-d_b)\omega u$ temporarily. On $u_0=r_0$ the remainder and all its parameter derivatives have the double zero at $r_0=R_0$ throughout this variation.

For explicit control use complex polydisks of radius $.0005$ in $\kappa,g(R),r_0,u_0$ or on the diagonal in $r_0=u_0$. The analytic formulas for $Q_c$ and its row-1 remainder have absolute value below $10^{30}$. Indeed $|r|,|u|<14$, $\Re r,\Re u>1.9$, $|\Im r|<.01$, $|p|>.30$, $|L|,|W|<10^7$ by the exponential integral on a straight segment; the polynomial bounds above still hold, $|Y|,|\eta|,|w|<10^7$, their derivatives below $10^8$, and $|\mathcal D|<10^{13}$. Cauchy's inequalities bound the mixed parameter/normal derivative by $4\cdot10^{36}$ and the mixed parameter/twice-diagonal derivative by $1.6\cdot10^{40}$. Compare first with the diagonal and then integrate twice along it: the remainder error is less than $10^{-9}[(r_0-R_0)^2+r_0-u_0]$ in row 1, while the direct parameter derivative suffices in the remaining rows. The removed term changes by less than $10^{-12}\omega u$, absorbed by the slack in (72.3). Nonnegativity of v transfers directly (the numerator polynomial uses $s=4(r-R)/(r+3)$, changing by less than $10^{-49}$; after division by $s^2$ in row 1 its derivative in s is bounded by $10^6$).

Thus endpoint interpolation gives $Q\ge 9\cdot10^{-7}T_*(r_0,u_0)-10^{-12}\omega u$ at all four vertices. By (72.3) and $E[u/L]=1/P$, this forces $\omega=0$ and $r_0=R_0=u_0$ everywhere. That is precisely the centered seven-ball of mass a.

**Independent audit:** Geometry and Rank independently checked the analytic and exact arithmetic interfaces. The coordinator reran all three strips and independently certified the directed true-radius bracket by a Machin–Taylor series and exact quantile bisection ([code](V072-chi67-independent-knot.py), [output](V072-chi67-independent-knot.out)). In particular no rounded contact is substituted for the exact tie.

