# R272. Combine first, optimize once

**Conditional on the S30 and exterior apertures, not on any terminal comparison.** In R271 notation suppose \(.22\le b\le.25,\ .76\le y\le1-.57\gamma D\), \(\sigma=.49\) available, \(D\le.34,\gamma\le.70,\lambda\le.37,\kappa\le.46,t\le.69\). Then
\[
 D<.24,\qquad\gamma<.61,\qquad\lambda<.31,\qquad t<.63 .
\]
We retain the even-odd fit until the end by **one positive linear combination** of the two pressure estimates, instead of refining the normal loss in a separate iteration.

### 1. Moving cap

Repeat R271 §1, now with \(k=.46,\ e=k/16,\ g=.490,\ \beta=2.071,\ T=1.016,\ B=.25\). First take \(g=.489\), since \([2+(2+.34\cdot.37)/16]g-3g^2/16<.99814\); the size fraction of R271 §1 at \((\gamma,k)=(.70,.46)\) using .57 instead of .33 is \(<.297002\), so .34 may be lowered to .30 and .490 holds (test \(<.999631\)). The same floor gives the stated bounds with \(\beta\).

Set \(z=(\gamma-.61)_+/.09,\ \gamma_*=.61+.09z\). Take
\[
\begin{array}{cl}
d_*=.240+.075z,\quad\omega=.156+.076z,\quad h=.153+.060z,&K=1.070+.045z,\quad\rho=B+h,\\
L_1=.0305+.011z,\quad L_2=.011+.0025z,\quad\alpha=.077,&m=.183+.074z,\quad n=.195+.045z.
\end{array}
\]
Then (271.2) holds, with \(1.514\) replaced by \(1.510\), i.e.
\(\mathcal N\le V=g^2B^2+B(\rho+gB)(\gamma-g+1.510\kappa/16)+m^2\kappa/16\le V_*<n^2\), where the star means \(\gamma_*,k\).

Here are the polynomial checks, in the order of R271. Size and translation numerators with \(r_0=\gamma_*-g+1.51e\) and multiplier .57 have positive coefficients with constants \(>.000573,.000883\); the size fraction increases since \((g-e)^2>.57r_0^2\). The K margin is concave and \(\ge.000958\). Both translated summand margins at \(y=.76,1\) have positive coefficients with constants \(>.000035,.000325\). The L margins \(2gBL_1-Ked_*,2(h+.76B)L_2-Ked_*\) are concave and positive-coefficient respectively, with minima \(>.000069,.000162\). For the three midpoint tests the margins after subtraction from \(m^2\) have constants \(>.000310,.01825,.000158\); in the first two the linear coefficient is positive and the quadratic exceeds the absolute cubic, while in the last the linear exceeds the sum of absolute higher coefficients. Finally \(V_*\) has coefficients \((.0374373759375,.0150536025,.001507435)\) and \(n^2-V_*\) has positive coefficients.

As in R271 the bound for \(W\) is \(<.487\), so \(T\beta(.487)/.22<9\) and R255 gives \(\operatorname{Sym}G\succeq-b(y-1/(T\beta))I\). The same Sylvester bound gives \(L_-=.47(.22)\), \(L_+=\rho+TK\rho ed_*/4\).

### 2. The two simultaneous estimates

Use \(u=.96,s=.022+.015z\) in R270.2. Keeping y together in two terms gives
\[
 b^2[2u(y-1/(T\beta))(\gamma-\lambda)-y\lambda/2]
 \le .066u(\gamma_*-\lambda)-.03125\lambda .
\]
Indeed substitute \(\gamma_*\) first using \(y>1/(T\beta)\); then use \(y\le1\) by \(2u(.61-.37)>.37/2\), and finally \(b\le B\) since the resulting bracket is positive. We use \(.066u+.03125>.0946\).
Put
\[
 p_0=u^2Bd_*(m^2/(8s)-L_-/2),\quad
 p_*=.033+.013z,\quad Z=\gamma-X.
\]
Both endpoints in R270 §2 are below \(p_*\) by concavity of the margins, the smaller minimum being .000073. Hence as in R271,
\[
\begin{split}
 Z&\le A+(P-.0946)\lambda+C_*\sqrt{\lambda/2},\\
 A&=.9984V+.06496\gamma_*+u^2Bs(\kappa+\gamma_*),\qquad
 P=p_0(\beta\gamma_*-2V),\\
 C_*&=u^2\left\{n[(1+TK)p_*/2+Ked_*]
 +s(L_++B)e[.62+d_*(K+\beta^2 k d_*)/.62]\right\}.
\end{split}
\]
Use the convex increasing \(m^2/s\) for \(p_0\le .007663+.004780z\), so \(.9984-2p_0\lambda>.989\). The slopes in \(\kappa,\gamma\) of the whole right side are at least
\[
 .989[1.51B(\rho+gB)+m^2]/16+u^2Bs>.019,\qquad
 .989B(\rho+gB)>.12.
\]
The endpoint values of \(A_*,C_*\), which have nonnegative coefficients, are \(<.082427,.109273\) and \(<.008038,.014168\), respectively. For \(P_*\) multiply the upper chord for \(p_0\) by \(\beta\gamma_*-2(.037437+.015053z)\), a positive increasing affine function. Therefore
\[
 Z \le .0825+.0268z+(-.0854+.0076z)\lambda
       +(.0081+.0063z)\sqrt{\lambda/2}
       -.019(.46-\kappa)-.12(\gamma_*-\gamma).                \tag{272.1}
\]

For the other estimate use V276.3 at zero shift, \(\sigma=.49\). With \(\rho\le.463,K\le1.115,c\le .315 e,\lambda\le.37,\gamma\le.70\), one gets \(\delta<.029,\ \Psi>.1058\), and as in R271 §3 the coefficient of \(\kappa\) is at least \((1-B^2/4)^2-B^2\{.006+.49[2(1.016)(1.029)+.125]^2/32\}>.963\). Thus
\[
 .235\kappa\le .225-.3775\gamma+Z .                           \tag{272.2}
\]

### 3. The cancellation

Add \(\theta=.019/.235\) times (272.2) to (272.1), giving
\[
 (1-\theta)Z\le .0825+.0268z+(-.0854+.0076z)\lambda+
 (.0081+.0063z)\sqrt{\lambda/2}-.019(.46)+
 \theta(.225-.3775\gamma_*)-(.12-.3775\theta)(\gamma_*-\gamma).
\]
At \(\gamma=\gamma_*\) use T223.2 as in R271 §3, with the tangent at \(\lambda=\gamma_*/2\) of the upper bound for Z. The tangent slope has magnitude \(<.095\), so the completion costs less than \(.095^2(.70)\sqrt{.35}/4<.001\). Using \(\sqrt{\gamma_*/2}<.55228+.0408z,\ \sqrt{\gamma_*}/2<.3906+.029z\) yields
\[
 \gamma_*\le .55228+.0408z+.05489+.02745z+.00058z^2+.001,
\]
impossible throughout. Thus \(\gamma<.61\), and the size fraction is \(<.23836\).
If \(\lambda\ge.31\), the combined upper bound for Z is decreasing there, and at .31 gives \(Z<.05446-.097(\,.61-\gamma\,)<.057-.09(\,.61-\gamma\,)\). Consequently by T225,
\[
 \lambda\le\gamma-X^2/(1+1/128)
 \le \gamma-(.91\gamma-.0021)^2/(1+1/128)<.30657 ,
\]
using \(\gamma\ge .49-1.51e\) and monotonicity through .61. Finally \(E\sqrt q>.94\) as in R271, and T269a gives \(t<.63\).