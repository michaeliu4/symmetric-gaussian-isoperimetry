# V069. Complete rank-six contact exclusion on the rank-four arc

Geometry and the coordinator independently replayed all seven coupled price and radial sign rows; Geometry and the coordinator also checked the projection identity, Taylor bounds and affine pressure/mass interfaces. Use [R097–102](R099-100-SHIFTED-COVARIANCE-PRICES.md), [V067](V067-CHI4-COMPLETE-RANK-TEN-CONTACT-EXCLUSION.md), [S095](S095-CHI4-SHORT-SUPPORT-BOUNDS.md), and [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md). [Replay](V069-rational-sign-replay.py) · [Output](V069-rational-sign-replay.out).

## V69. Rank six at the χ₄ contact: a simultaneous angular divergence and support-variance test

**Scope.** In G81's prospective first-departure aperture for χ₄, including the analogous lower-knot winners with those pressure hypotheses, effective rank six is impossible. This does not alone identify any unrestricted profile. It relies on the G81 contact geometry and support inputs. It combines R101a's gradient gauge with V67's trace pricing. The final quantitative signs use a substantial exact rational scalar certificate, not unrestricted computer-free inequalities.

### 1. Geometry and notation

Take a smooth compact centrally symmetric convex ordinarily even volume-stable stationary core with \(n=6,\ d=5,\ x=r\vartheta,\ t=r^2,\ u=x\cdot\nu,\ G=t-u^2,\ H=\operatorname{tr}A=u-b,\ A=d\nu,\ q=\mathrm{tr}A^2\). Denote its Gaussian probability mass and perimeter by \(m,P\), write E for normalized Gaussian boundary expectation, and \(E_\sigma\) for angular probability. We assume \(\tau_{45}\le m\le\tau_{34}\), \(P=j_4(m)\), \(.487\le b\le b_4(m)\le.577\) as in G81. Use R94's \(r\le10.5\) and the following \(h\le u,\ 3-Eq\le C_*\) from R95 (first two h), S83 (remaining h), R100 (all \(C_*\)):

    b₀     b₁      h       C*
    .487   .490    2.08    2.714
    .490   .500    2.00    2.710
    .500   .510    1.915   2.697
    .510   .515    1.875   2.683
    .515   .526    1.83    2.676
    .526   .550    1.82    2.660
    .550   .577    1.81    2.624

Put
\[
 L=r\rho_n(r),\quad W=F_n(r)-.60058488,\quad \omega=m-.60058488,\quad
 p_\omega=.537976-.52131\omega-\tfrac32\omega^2.
\]
Thus \(E_\sigma f=P E[uf/L],\ E_\sigma W=\omega\). The χ₄ derivatives as in S86 give
\[
 \max\{0,.29(b_0-.52132)\}\le\omega\le.01706,\qquad P\le p_\omega.
\]
Explicitly \(j_4(.60058488)<.537976,\ .52131<b_4(.60058488)<.52132,\ 3<-j_4''<3.30\) on the interval, and \(b\le b_4(m)\). Consequently
\[
 E[(L-u p_\omega+(b-\delta_p)u(W-\omega))/L]\le0
\]
for **any** \(\delta_p\). We do not constrain the sign of \(b-\delta_p\): the term is centered.

### 2. Coupled price and exact angular gauge

Use V67 (67.1)–(67.2) with \(U_c=2.4,\ U_*=2.55,\ \zeta=.4,\ \eta=(U_c-\zeta)/n=1/3\) and n=6 throughout. These choices are legitimate: \(U^2\le d+bU\) gives \(U<2.55\), hence \(D=(1-Eq)/b\ge1/U>.30\). Write
\[
 \theta=1.5,\quad \Lambda=\theta\lambda\alpha^2\, .537976(n+4)/(4n),\qquad
 \mathcal B(u)=A_0+B_0(u-U_c)+C_0(2/U_c-u/U_c^2+2(u-U_c)^2/(b_1 U_*^2)-.4).
\]
Here \(A_0,B_0,C_0\) are V67's scalar A,B,C. By (67.2) checked below,
\(\Lambda\|(E x\nu^\top-\zeta E\nu\nu^\top)^\circ\|_F^2\le E\mathcal B(u)\).

Let \(\phi,\Psi,\psi\) be radial functions, \(e=.28,\ \lambda>1,\ \mu=.35\). Define
\[
 f=(1-b\zeta)(W-L/n+.537976e)-\zeta Lt/(nu),\quad Z=\phi-c_*-\alpha f.
\]
R97 identifies \(\Pi_2 f\) exactly, with squared norm \((n+2)P^2/(2n)\) times the squared traceless norm above. R101a gives
\[
 \|\Pi_2 Z\|^2\le E_\sigma\!\left[\frac{(Z+2n\Psi+\mathcal D\psi)^2}{1-\mu}
 +\frac{2ntG}{\mu u^2}(u\psi-\Psi')^2\right],\qquad
 \mathcal D\psi=r\psi(du-tH)+\frac Gu(2r\psi+t\psi').
\]
Indeed the sphere vector \(B=u\psi\nabla_\sigma r\) has divergence \(\mathcal D\psi\): the radial differential maps it to \(r^3\psi X/u\) with \(X=x-u\nu\), and the angular area element is proportional to \(ur^{-n}\) times boundary area. For a unit degree-two harmonic Y, integrate against Y using \(Z+2n\Psi+\mathrm{div}_\sigma B\), and add \((B-\nabla_\sigma\Psi)\cdot\nabla_\sigma Y\). Both corrections cancel by integration by parts; apply weighted Cauchy using \(\|\nabla_\sigma Y\|^2=2n\) and \(|\nabla_\sigma r|^2=tG/u^2\).

For polynomial implementation put
\[
\begin{aligned}
 J_3&=G/u+r(u-h)(r-u)(u-z)^2/(hz^2u),\quad z=2.65,\\
 a&=\phi-c_*-\alpha(1-b\zeta)(W-L/n+.537976 e)+2n\Psi
       +r\psi(du-tH)-u(2r\psi+t\psi'),\\
 c&=\alpha\zeta L/n+2r\psi+t\psi',\\
 \mathcal R&=\frac{u a^2+2tac+t c^2(u+J_3)}{1-\mu}
 +\frac{2nt}{\mu}\{G(u\psi^2-2\psi\Psi')+J_3(\Psi')^2\}.
\end{aligned}
\]
Since \(a+tc/u=Z+2n\Psi+\mathcal D\psi,\ J_3\ge G/u\), \(\mathcal R\) majorizes u times the expression in the angular expectation. It is cubic in u. Now use
\[
 \mathcal D_*=\theta\left[u\{2\phi(W-\omega)-(W-\omega)^2\}
 -\frac{(r\phi')^2J_3}{4(n+2)}
 -\frac{(n+4)\lambda}{2(n+2)(\lambda-1)}\,\mathcal R\right]-L\mathcal B(u).
\]
By the angular variance argument in V67, \(E[\mathcal D_*/L]\le0\): split into the degrees 0, 2 and ≥4; bound \(\|\Pi_2\phi\|^2\) by \(\lambda\alpha^2\|\Pi_2 f\|^2+\lambda\|\Pi_2 Z\|^2/(\lambda-1)\) and use the gauge estimate.

### 3. Integration and exact polynomial signs

Keep G83's fields \(Y=Y_0-k(b-b_0),\ \eta_r,\ v,\ w_r\), where subscripts r distinguish field names from spectral constants, not derivatives. Set \(D_r v=(d-t+bu)v'/r+(G/t)(v''-v'/r)\), \(\mathcal M(g)=(1-bu+(1-n/t)u^2)g-Gg'/r\). Define
\[
\begin{aligned}
 Q_K={}&L-u p_\omega+(b-\delta_p)u(W-\omega)+\mathcal D_*\\
 &+\mathcal M(Y)+(4-u)\mathcal M(\eta_r)+KHG\eta_r\\
 &+(r-u)^2\mathcal M(w_r)+2(r-u)G(KH-1/r)w_r\\
 &+L[v(\ell uH^2-H)+uD_r v],\\
 \ell={}&\max\{1/d,(1-2K)/(d-1)\},\qquad K\in\{0,1/(2d),1\}.
\end{aligned}
\]
Thus \(E[\min_K Q_K/L]\le0\) as in G82–83: the radial divergences have zero integral with \(K=A(X,X)/(GH)\), and \(D_\Sigma u=H-u q\), \(v\ge0\), \(q\ge\ell H^2\) allow the last term. Minimize piecewise affine functions of K at the three knots. The expression is affine in \(\omega\) because \(\theta=1.5\) exactly. The gauge contribution is concave in b, and the remaining quadratic coefficient is \(u(k+L\ell v)\). At all four corners of the indicated b and \(\omega\) rectangle test
\[
 Q_K-u(k+L\ell v)(b_1-b_0)^2/4-10^{-6}.
\]
Strict positivity contradicts the integral inequality.

The companion V69 replay's ROWS literal is exact data, using the V67 conventions. After \(n,b_0,b_1,h,e,C_*,\zeta,\lambda\), read the vector as \(a_0,a_1,c_0,\ldots,c_6,\Psi_1,\ldots,\Psi_5,\psi_0,\ldots,\psi_4,c_*,\alpha\). Use \(s=4(r-4.5)/(r+4)\), \(\phi=a_0 W+a_1 L+\sum c_i s^i,\ \Psi=\sum\Psi_i s^i,\ \psi=\sum\psi_i s^i\); these angular parameters are shared by all seven strips. The next vector consists of 54 integers scaled by \(10^{-14}\), exactly as V67: \(Y_0,\eta_r,v,w_r\) ascending s powers of degrees \(12,12,5,10\), then \(A_0,B_0,C_0,\gamma_0,\gamma_1,\delta,\theta,k,0,0,\delta_p\). Finally read the six spectral knots as in V67.

Use the same V67 spectral interval checks, degree 16 after clearing (67.2) by \(z'(1+(z')^2-b_1 z')^2\) with \(z'\) denoting that test's spectral variable. All coefficients exceed \(8\cdot10^{-7}\), and \(C_0+\Lambda b_1 U_*^2/(2n)>.001\). For the remaining tests use G82 Taylor data on the V67 half-cells with upper radius 10.5, radial multiplier \(r^3(r+4)^{14}\), radial degree 96 and angular degree four. In particular \((r+4)^6\) clears each of \(a,c,\psi,\Psi'\); after clearing, a and c have radial degree at most 38 after substituting u affine in r. Thus the additional mixed products have degree at most \(3+2+2+4+76=87\). The Taylor allowance from V67 remains sufficient. On this aperture \(|s|<2,\ |s'|<1.1\), hence by direct substitution \(|\phi|<6,\ |r\phi'|<120,\ |\Psi|<.06,\ |\psi|<.01,\ |\Psi'|<.08,\ |\psi'|<.02,\ |a|<200,\ |c|<3,\ J_3<1000\). The two derivatives of \(\mathcal D_*\) with respect to L and \(1-F_n\) each have magnitude below \(10^9\). Together with the G82–83 terms, the \(10^{-17}\) density and tail errors cost less than the subtracted \(10^{-6}\).

The degree-96 Bernstein coefficients of \(Jv\) exceed .000018 times those of \(J=(r+4)^{14}\). The four-degree angular coefficients normalized and rounded downward as in V67 exceed \(10^{-5}\) after at most six halvings; their weakest minimum is \(>1.0039\cdot10^{-5}\). This supplies the strict contradiction in each row.
