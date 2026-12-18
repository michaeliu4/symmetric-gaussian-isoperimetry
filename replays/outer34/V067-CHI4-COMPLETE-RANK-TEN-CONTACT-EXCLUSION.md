# V067. Complete rank-ten contact exclusion on the prospective rank-four arc

Geometry and the coordinator separately reran all seven coupled prices and radial quartic rows, and Geometry cold-checked the variance credit. Use [G088](G088-CHI4-CONTACT-EXCLUSION-RANKS-FOURTEEN-AND-FIFTEEN.md), [G090](G090-CHI4-CONTACT-EXCLUSION-RANKS-ELEVEN-TWELVE.md), [R097–100](R099-100-SHIFTED-COVARIANCE-PRICES.md), and [S095](S095-CHI4-SHORT-SUPPORT-BOUNDS.md). [Replay](V067-rational-sign-replay.py) · [Output](V067-rational-sign-replay.out).

## V67. Angular tensor cost paid by support variance; the remaining rank-ten χ₄ aperture

Under G81's compact contact hypotheses (including the corresponding lower-knot pressure conditions), a core of effective rank 10 cannot occur. G84 treated b≤.47. Below is the remaining interval. This concerns prospective contacts, not arbitrary symmetric sets without the G81 reduction. The method uses ordinary volume-preserving even stability. The last sign verification is a substantial reproducible rational scalar calculation, not a computation-free proof.

### Coupled spectral cost

Keep S80 and R97–98 notation: \(T=E x\nu^\top,\ N=E\nu\nu^\top,\ U=\mathrm{tr}\,T=Eu,\ D=(1-Eq)/b,\ a_\zeta=\|(T-\zeta N)^\circ\|_F^2\). Use n=10, d=9, \(\zeta=.4,\ U_c=3,\ \eta=(U_c-\zeta)/n=.26,\ U_*=3.31\). Since \(U^2\le E|x|^2=d+bU\) and \(b\le.577\), \(U<U_*\). Also \(D\ge1/U>.30\).

Here is the useful change to R98. Allow the bound for the uncentered square to depend affinely on U and D. For constants A,B,C with \(-\Lambda b_1 U_*^2/(2n)\le C\le0,\ \Lambda>0\), suppose
\[
 \Lambda\|T-\zeta N-\eta I\|_F^2
 \le A+B(U-U_c)+C(D-.4).
\]
Then
\[
 \Lambda a_\zeta\le E \mathcal B(u),\qquad
 \mathcal B(u)=A+B(u-U_c)+C\left(\frac{2}{U_c}-\frac{u}{U_c^2}
                   +\frac{2(u-U_c)^2}{b_1 U_*^2}-.4\right).                \tag{67.1}
\]
Indeed S80's centered dilation gives \(D\ge 1/U+2\operatorname{Var}(u)/(bU^2)\). Tangent-majorize the negative C/U at \(U_c\). The positive correction \(-2C(U-U_c)^2/(b_1U_*^2)\) from centering u is paid by the exact negative trace term \(-\Lambda(U-U_c)^2/n\). This retains a support-variance gain at **every** u without partitioning by the unknown mean.

A sufficient scalar test for the premise, via R98, is
\[
 A+B(ng-U_c)+C(D-.4)-n\Lambda(g(1-\zeta z)-\eta)^2
 +(\gamma_0+\gamma_1 D)(ngz-1)-\delta(ngz^2-D)>0,                        \tag{67.2}
\]
where \(\delta\ge0,\ g=z/(1+z^2-b_1 z)\), \(z>0,\ \max\{.30,3z+1/z-b_1-2/b_0\}\le D\le(C_*-2)/b_0\). R98's Loewner interpolation is unchanged: the extra B term is affine in the diagonal variable, and the C term is constant at fixed D. No commutation of T,N is needed.

### Three angular observables

Use G82–85 notation \(L=r\rho_n(r),\ T_0=1-F_n(r),\ t=r^2,\ G=t-u^2,\ W=.39941512-T_0,\ \omega=m-.60058488,\ s=4(r-4.5)/(r+4)\); \(J_3\) as in G84. Introduce
\[
 \phi=a_0 W+a_1 L+\sum_{i=0}^6 c_i s^i,\quad
 v_0=\phi-c_*-\alpha(1-b\zeta)(W-L/n+.537976\,e),\quad
 v_1=\alpha\zeta t L/n.
\]
For \(\theta>0,\lambda>1,\ \Lambda=\theta\lambda\alpha^2\cdot.537976\,(n+4)/(4n)\), define
\[
 \mathcal D=\theta\left[
 u\{2\phi(W-\omega)-(W-\omega)^2\}
 -\frac{(r\phi')^2 J_3}{4(n+2)}
 -\frac{(n+4)\lambda}{2(n+2)(\lambda-1)}
 \{u v_0^2+2v_0v_1+v_1^2(u+J_3)/t\}\right]-L\mathcal B(u).
\]
Then \(E[\mathcal D/L]\le0\). Indeed, with \(E_\sigma\) angular probability, \(E_\sigma W=\omega\). Thus the first braces integrate angularly to at most \(\operatorname{Var}_\sigma\phi\). Even harmonics, separating degree two from degree four and above, give
\[
 \operatorname{Var}_\sigma\phi\le E_\sigma|\nabla_\sigma\phi|^2/[4(n+2)]
   +(n+4)\|\Pi_2\phi\|_2^2/[2(n+2)].
\]
Bound the squared projection by
\(\lambda\alpha^2(n+2)P^2a_\zeta/(2n)+\lambda E_\sigma(v_0+v_1/u)^2/(\lambda-1)\)
using R97, as constants do not affect the projection. Use \(E_\sigma f=P E[uf/L]\), \(|\nabla_\sigma\phi|^2=(r\phi')^2G/u^2\), \(1/u=(u+G/u)/t\), \(G/u\le J_3\), and (67.1), with \(P\le.537976\). This proves the claim.

Add \(\mathcal D\) to the G83 corrected expression (including the \((r-u)^2\) drift, but **not** G84's angular addition). As in G82, the minimum over \(K=0,1/(2d),1\) after division by L must have nonpositive expectation. \(\mathcal D\) is concave in b and in \(\omega\) separately. Thus no additional pressure correction is needed; G82–83's endpoint reserve is unchanged. Test \(\omega=0,.01706\) using G81.

### Explicit certificates and scope

Use the following seven strips, in order, with \(r\le14.3\) by R94, \(h\le u\) by R95 for the first two and S83 thereafter. \(3-Eq\le C_*\) comes by inclusion from R96.

    b₀     b₁      h       C*
    .470   .490    2.08    2.484
    .490   .500    2.00    2.430
    .500   .510    1.915   2.401
    .510   .520    1.83    2.401
    .520   .540    1.82    2.343
    .540   .560    1.81    2.343
    .560   .577    1.81    2.343

Exact decimals in the companion V67 replay's ROWS literal give \(n,b_0,b_1,h,e,C_*,\zeta,\lambda\), then the angular vector \((a_0,a_1,c_0,\ldots,c_6,c_*,\alpha)\), then 54 integers divided by \(10^{14}\), then six spectral knots. Read the scaled integers as the 43 coefficients of G83's \(Y_0,\eta_{\rm radial},v,\zeta_{\rm radial}\) of degrees 12,12,5,10; then \(A,B,C,\gamma_0,\gamma_1,\delta,\theta,k,w,z_{\rm trace},\delta_{\rm pressure}\). The last five fields have the G85 meanings; \(z_{\rm trace}=w=0\) here. \(0<\theta<2,\ 10<\lambda<17,\ 0<\alpha<.14\). The nonnegative margin \(C+\Lambda b_1 U_*^2/(2n)\) exceeds .0055; \(\delta>0\) throughout.

For (67.2), let \(f(z)=3z+1/z-b_1-2/b_0,\ D_+=(C_*-2)/b_0\). The six listed knots in order are \(a,x_1,x_2,y_1,y_2,b'\) with \(f(a),f(b')>D_+\), \(f(x_1),f(y_2)\ge.30\), \(f(x_2),f(y_1)\le.30\), and \(a<1/\sqrt3<b'\). Check \(D=D_+\) throughout \([a,b']\); also \(D=f(z)\) on \([a,x_2],[y_1,b']\) and \(D=.30\) on \([x_1,y_2]\). This covers both relevant endpoints, sufficient by affinity. Multiply by \(z(1+z^2-b_1 z)^2\). Insert all interior knots from .17,.22,.27,…,1.82 and expand on each resulting interval in degree-16 Bernstein form. All coefficients exceed \(8\cdot10^{-7}\).

For the remaining sign use exactly G82's degree-32 Taylor conventions and reserve, G84–85's half-cells and degree-96 radial Bernstein coefficients after clearing by \(r^3(r+4)^{14}\), with angular degree four. The denominator t in \((u+J_3)/t\) is absorbed by the \(t^2\) factor in \(v_1^2\); the polynomial degree bound remains below 96. Explicitly, \(r\phi'\) has polynomial part with denominator \((r+4)^7\), and after substitution \(u=h+(r-h)x\) the gradient numerator has degree at most \(17+2(32+2)+4=89\). The mixed \(v_1^2/t\) term has degree at most \(17+64+2+4=87\). The G82 absolute Taylor errors are below \(10^{-17}\) for L and \(T_0\). On the whole error neighborhood, use \(|s|<3,\ |s'|<1.1,\ |L|<3,\ |W|<1,\ |v_0|<355,\ |v_1|<4,\ |\phi|<350,\ |r\phi'|<14000,\ |\partial_L(r\phi')|<17,\ J_3<4000\); the last follows also from \((r-u)[1+r((u-3.4)^2+h(6.8-u))/(h\,3.4^2)]\) and \(1.81\le h\le u\le r\le14.3\). The two partial derivatives of \(\mathcal D\) with respect to L and \(T_0\) are each below \(10^9\) in absolute value. Including G82–83's pieces directly (coefficient magnitudes below 2), the total perturbation is below the already subtracted \(10^{-6}\).

As in G85, the two contributions to the normalized Bernstein coefficients are separately rounded downward to multiples of \(10^{-24}\), then added. The degree-96 coefficients of \(Jv\) exceed .000015 times those of \(J=(r+4)^{14}\); angular halving to depth at most six gives coefficients above \(10^{-5}\) everywhere. These simultaneous rational coefficient checks exclude all seven strips and so finish the rank-ten assertion. They do not by themselves supply a general-rank theorem.
