# R143. The positive-side full-rank test at the nine/ten crossing

**Claim (targeted certificate).** Let $m=\tau_{9,10}$, $R=r_{10}(m)$, $p=\rho_{10}(R)$ and $\beta=R-9/R$. Let a smooth compact centrally symmetric convex core in dimension 10 have Gaussian mass m and perimeter $P\le p$, ordinary even constrained stability, and satisfy $H=u-b$ for the outward normal. Assume
\[
 .3332\le b\le.341,\qquad P/m\ge.978.
\]
Then it is the centered ten-ball. No free line or pressure lower bound $b\ge\beta$ is used. This is a targeted computer-assisted sign certificate, not a general or computer-free argument. R141 treats a separate, opposite sign under additional profile hypotheses.

## 1. Geometric reduction

The brackets below give $P/m<.9791$. By S98t,
\[
 h=2.27\le u\le r\le 19.3,\qquad
 \|(T-\zeta N)^\circ\|_F^2\le .0378\,E[G+(u-R)^2],\quad\zeta=.76.
\]
Here $r=|x|$, $u=x\cdot\nu$, $X=x-u\nu$, $t=r^2$, $G=|X|^2$, $T=E x\nu^\top$, $N=E\nu\nu^\top$, E is Gaussian boundary probability and $A=d\nu$. Write $n=10,d=9$ and
\[
 g(r)=e^{-r^2/2}/384,\quad L=r^{10}g,\quad W=\int_R^r y^9g(y)\,dy.
\]
In angular probability $E_0 F=P E[uF/L]$, $E_0W=0$ **exactly**. Adapt V71–72 as in V77, keeping only the double-zero construction at the knot. Constants $K=A(X,X)/(GH)\in[0,1]$ (use $1/d$ at $G=0$), $\mu=.7$,
\[
 f=(1-b\zeta)(W-L/10+Rp/10)-\zeta(tL/u-R^2p)/10
\]
are used with V71's $\mathcal G,\mathcal D$. Take the two integer arrays in the companion rank-R143.py divided by $10^{12},10^{17}$ respectively, with zero-based indices and V72 §2 fields; i.e. write $[a_i:a_j]=a_i+a_{i+1}s+\cdots+a_j s^{j-i}$, $s=4(r-R)/(r+3)$, $e=1-s/4$, and put
\[
\begin{aligned}
 \phi&=s[a_0:a_8]+(r-u)e^3[a_{23}:a_{28}],\\
 \Psi&=s[a_9:a_{15}]-R^3(b-\beta)a_{16}/20+(r-u)e^4[a_{29}:a_{34}],\\
 \psi&=e^5[a_{16}:a_{22}]+(r-u)e^6[a_{35}:a_{40}],\\
 \alpha&=a_{41},\quad\lambda=a_{42},\quad\theta=c_{57},\\
 Y&=[c_0:c_{15}],\quad\eta=[c_{16}:c_{31}],\quad v=[c_{32}:c_{42}]=.0003s^2,\quad w=[c_{43}:c_{54}],\\
 d_b&=\beta+(b-\beta)Y'(R)/p.
\end{aligned}
\]
In particular $0<\theta<1,\ 0<\alpha<.1,\ 15<\lambda<16$. The only meaning of the first component 0 of the row is to select the knot formulas; the actual pressure endpoints are $.3332,.341$ and both offset variables are zero. The last two auxiliary coefficients $c_{55},c_{56}$ do not enter.

Define
\[
\begin{aligned}
 u\mathcal A={}&u^2(2\phi W-W^2)-\mathcal G(\phi_r,\phi_u)/48\\
 &-\frac{14\lambda}{24(\lambda-1)}
 \left\{\frac{\mathcal D^2}{1-\mu}+
           \frac{20}{\mu}\mathcal G(\Psi_r-u\psi,\Psi_u)\right\}
 -u L\,\frac{14}{40}\lambda\alpha^2\, .553099\cdot .0378\,\{G+(u-R)^2\}.
\end{aligned}
\]
Then $P E[\mathcal A/L]\le0$. Indeed $E_0(2\phi W-W^2)\le\operatorname{Var}_0\phi$ by $E_0 W=0$. Use the even degree-2 projection $\Pi_2$,
\[
 \operatorname{Var}_0\phi\le E_0|\nabla_0\phi|^2/48+(14/24)\|\Pi_2\phi\|_2^2,\quad
 \|\Pi_2\phi\|_2^2\le \lambda\alpha^2\|\Pi_2 f\|_2^2+
 \frac{\lambda}{\lambda-1}\|\Pi_2(\phi-\alpha f)\|_2^2.
\]
V71 bounds the last term; R97 gives $\|\Pi_2 f\|_2^2=(12/20)P^2\|(T-\zeta N)^\circ\|^2$. Thus the displayed costs suffice, using $P\le p<.553099$ once in the last price.

Let $M(F)=[1-bu+(1-n/t)u^2]F-GF'/r$ for radial F. Set
\[
\begin{aligned}
 Q={}&L-pu+d_bu W+M(Y)+(r-u)M(\eta)+(r-u)^2M(w)\\
 &+(\eta+2(r-u)w)G(KH-1/r)
 +L\{v(\ell u H^2-H)-v'KHG/r\}+\theta\mathcal A,\\
 {\cal K}={}&\{(0,1/8),(1/36,17/144),(1/12,1/9),(1,1/9)\}.
\end{aligned}
\]
As in (72.3), 
\[
 P E[\min_{(K,\ell)\in{\cal K}} Q/L]\le P-p\le0. \tag{143.1}
\]
The three leading terms contribute precisely $P-p$, the M and tilt terms integrate to zero by tangential divergence, and so does the v term before replacing $q/H^2$ by $\ell$ by the drift of u. Since $v\ge0$ and $q/H^2\ge K^2+(1-K)^2/8$, take the upper envelope of tangents at $0,1/18,1/9$. The resulting expression is concave on each linear segment by V71; its extreme tests are the four displayed vertices. Take
\[
 Q_c=Q-\delta L v\ell u,\qquad \delta=(.341-.3332)^2/4.
\]
Then Q is bounded below by linear interpolation in b of $Q_c$ at the two pressure endpoints, since the sole adverse b-quadratic comes from $Lv\ell uH^2$. The knot cancellation works throughout, whether or not $b\ge\beta$. Indeed at $u=r=R$ the first three terms vanish, with diagonal derivative $Rp(d_b-\beta)$, and $M(Y)$ has derivative $R(\beta-b)Y'(R)$. They cancel. The $\Psi$ shift annihilates the divergence residual at this point, $f(R,R)=0$, and the other terms vanish to second order along the diagonal.

## 2. Single-position exact sign check

Use
\[
 R_0=3.172133329552519447744005107223852035369477214469347502255162,\qquad
 R_0<R<R_0+10^{-60}.
\]
To check the bracket, at $y_i=R_0+i10^{-60}$, $i=0,1$, enclose $F_9^{-1}(F_{10}(y_i))$ within $10^{-66}$ either side of
\[
 3.00404876582308672639343720488576356304821849320395029130115632081557652+i10^{-60}.
\]
The opposing CDF gaps exceed $5.52\cdot10^{-67}$ in magnitude, and $\rho_{10}(y_i)-\rho_9$ over these brackets lies respectively in $(-2.050,-2.048)10^{-63}$ and $(1.297,1.298)10^{-63}$. The V72 Machin enclosures with exponential orders 139 and 140 and integrated series suffice. Use the known adjacent crossing. This gives
\[
 .56496671390891<m<.56496671390893,\quad .55309889637568<p<.55309889637569,\quad
 .33492597885468<\beta<.33492597885470.
\]

Apply V72 §§3–4's jet and signed bidegree $(128,8)$ Bernstein transform with radius powers adjusted as in V77. More precisely the script uses $R_0,\ g_0(R_0)$, recomputing $\beta,p$, and seeds $g_0(y), W_0(y)$ by
\[
 c\sum_{j=0}^{N}\frac{(-y^2/2)^j}{j!},\qquad c y^{10}\sum_{j=0}^{N}\frac{(-y^2/2)^j}{j!(10+2j)}-a_0,
\]
with $c=1/384$, $a_0=.5649667139089184201019305535519995376231925073347194081405560589841954$, orders 139 below 4 and 849 otherwise. Round to the nearest $10^{-75}$ and set $W_0(R_0)=0$. Use the V72 degree-37 recurrence, including the knot-cell $10^{-100}$ flooring with value and derivative restored, and $L_*=r^{10}g_*$, $W_*=W_0(y)+\int_y^r z^9g_*(z)\,dz$. First directed cells and seeds:
\[
 (2.27,2.6;2.1),\qquad (R_0,2.6;R_0),\qquad (R_0,3.5;R_0).
\]
Continue with $[y-.5,\min(y+.5,19.3)]$ seeded at integers $y=4,\ldots,19$. Set $u=r-j(r-h)$ and $T_*=(r-R_0)^2+r-u$. Verify
\[
 t(r+3)^{24}u(Q_c-10^{-6}T_*)\ge0
\]
at the two pressure endpoints and all four vertices. V72's signed floor convention is used (add one unit to a rounded-down value before multiplying by a negative entry, scale $10^{192}$). Only the first two radial coefficients at $j=0$ in the two directed knot cells are reset to exact zero by the preceding cancellation. Report: 19,608 univariate j tests, largest j bisection depth 2, no radial subdivision, no failed tests. This is an exact arithmetic verification at one candidate knot, not an enumeration of minimizing shapes.

## 3. Error bounds and transfer

Compare first to the analytic reference at $R_0$ with $g(r)=g_0(R_0)e^{(R_0^2-r^2)/2}$ and $W(r)=\int_{R_0}^r y^9g(y)\,dy$. The indicated exponential series tails in g are below $10^{-120}$ before rounding, and $|a_0-F_{10}(R_0)|<10^{-60}$. Seed errors against the reference are below $10^{-70}$ for g and $10^{-59}$ for W. The recurrence transports the first error by at most $e^{19/2+1/8}$ on the half-radius cells. The Fourier derivative bound gives
\[
 \frac{19.3^{10}\,37!!}{384\cdot38!\cdot2^{38}}<1.07\cdot10^{-24}.
\]
Thus both $L,W$ errors are $<2\cdot10^{-24}$, or $<2\cdot10^{-24}(r-R_0)^2$ on the two knot cells: there use $r\le3.5$ and $.573^{36}$ in place of $2^{-38}$ after factoring out the square. Knot-cell monomial flooring costs less than $10^{-70}(r-R_0)^2$. On other cells $|r-R_0|>.32$.

As in V72 use $\kappa=(R-h)/(R_0-h)$, $r=h+\kappa(r_0-h),\ u=h+\kappa(u_0-h)$. This covers the needed interval since $R>R_0$. Vary $\kappa,g(R)$ by less than $2\cdot10^{-60}$ each from $1,g_0(R_0)$, recomputing $R=h+\kappa(R_0-h)$ and the reference functions. On complex polydisks of radius $10^{-6}$ in these two parameters and $r_0,u_0$, or on the diagonal, we have $|p|>.45$ because $g(R)>.000017$ at the real center. Also $|r|,|u|<20,\ \Re r,\Re u>2,\ |\Im r|<.001$; the exponential bound on the straight segment gives $|L|<3, |W|<25$ ($|r|^{10}e^{-\Re(r^2)/2}\le1.001\cdot10^5e^{-5}$). Now $|s|<2.9, |s'|<1, |e|<1.18, |r-u|<18$. Absolute coefficient sums give
\[
 (|\phi|,|\Psi|,|\psi|)<(1200,8,5),\quad
 (|\phi_u|,|\Psi_u|,|\psi_u|)<(32,.34,.20)
\]
and r derivatives below $(2700,14,12)$. The radial fields and their first derivatives are bounded by $5\cdot10^5$. Thus $|\mathcal D|<10^8$ with L,W derivatives below 10, so the combined L,W sensitivity of $Q_c$ is below $10^{14}$, and its total bound is $10^{25}$. The jet errors therefore cost below $10^{-8}T_*$. By Cauchy's inequalities the mixed parameter/twice-diagonal derivative is bounded by $2\cdot10^{43}$, and the mixed parameter/normal derivative by $10^{37}$. The parameter derivatives preserve the double zero along the diagonal; compare first with this diagonal and then integrate twice as in V72. The parameter variation costs less than $10^{-9}T_*$.

Consequently $Q\ge9\cdot10^{-7}T_*$ at the four vertices (with $T_*$ in reference coordinates). By (143.1) the actual core must have $P=p,\ r=u=R$ identically. This proves the claim under the stated aperture hypotheses.

**Independent check.** Stability and the coordinator cold-read the geometric identities and analytic transfer. The coordinator independently checked the angular price via B067, reran the exact verifier to exit code zero, and directly enclosed the 60-digit knot interval using a different fixed-point implementation.

