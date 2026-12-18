# S-OPTION-19. Charge the weak fit at the actual support defect

Use S-OPTION-18 at the same ordinary T133/T240 core, \(0<b\le .18\). In addition to its conclusions, put
\[
 d_0=D/(1+D),\quad \Delta=.29-\lambda\ge0,\quad
 r=\frac{I((u-gb)(u-a)^2)}{bD},\quad R_+=(r-.425D)_+,\quad g=.495 .
\]
In S-OPTION-17 §4 notation we have the simultaneous costs
\[
 \begin{split}
 \boxed{\ \kappa<.662+.760\sqrt{d_0}-.096D-.50R_+
                    -(1.63+1.30\sqrt{d_0})\Delta\ },\\
 U_*+.75\zeta_N < 1.850+.106D+1.518\sqrt{d_0}
                       +1.10\lambda-.50R_+-(.18+2.60\sqrt{d_0})\Delta
 <1.855+1.50\sqrt D+1.10\lambda-.50R_+-(.18+2.60\sqrt{d_0})\Delta ,
 \end{split}
\]
where \(U_*=\mathcal Q(\Psi-E\Psi)/\epsilon+2\kappa+2(\gamma-\lambda)\).
This is a conditional interior estimate only. The point is that small support loss \(\lambda\) reduces **both** the diagonal and the mixed Cauchy charges; large excess r reduces the variance price on the normal field.

Use S-OPTION-17 row B with the following revised constants, where \(\hat r\) denotes the bound on \(E\theta/m\) (not the spectral r):
\[
\begin{array}{c|rrrrrrrr}
 &D_m&t_0&\gamma_0&\lambda_0&\kappa_0&\ell&\omega&P_0\\\hline
 &.20&.60&.575&.29&.986&.575&.125&.119\\
 &K&m_*^2&\hat r&J&q_*&H&j_*&Y_*\\\hline
 &1.098&.961&.211&1.006&.541&.722&.725&1.51\\
 &N_0&F_*&L_*&v&s_1&s_2&u&n_0\\\hline
 &.097&.265&.302&.197&.35&.29&.598&.237
\end{array}
\]
Here \(e=.0324(.986)\) and \(\mu=1.3055\). The initial hypotheses follow from S-OPTION-18 and S-OPTION-17 B, which was proved independently of this refinement. Replace the additive .0017 in S-OPTION-17 by .0015, since the mixed coefficient quotient in §2 is below .001481. The remaining substitutions in §§2–3 are recorded to facilitate hand verification:

* \(m^2\ge .96136\); the required five constants \(\hat r,J,q_*,H,j_*\) are below \(.210613,1.00436,.54013,.72118,.72468\) in order. At the indicated \(j_*,Y_*\), \(A(j_*,Y_*)=.9566784\) and \(U_Y<1.503\), giving \(Y<Y_*\) and \(M_1<.75876\), using \(A_p=A(j_*,Y_*)\).
* The first cubic margin \(2\omega(g-e)+(g+\ell\gamma_0)\omega^2-\gamma_0+g-(2-g)e\) exceeds .000584 and the two log-concave endpoint checks for \(P_0\) exceed .000214 and .000395; \(K(1-.20e)-1-(.18+P_0)^2>.00158\). The required \(N_0,L_*,u,v,F_*\) are below \(.09660,.30128,.59662,.19684,.26436\).
* The tangents in §3 give \(Z\le.142+.354(n-.237)+.232D\), with coefficient quotients below .141889, .353095 and .231336. Crucially,
\[
 n\ge g^2(1-e)+2gr\ge .237+.420D+.99R_+ .
\]
Indeed \(g^2(1-e)>.23719,\ r\ge(g-e)^2D/(1-g)\), and \(2g(g-e)^2/(1-g)>.42034\); if \(r>.425D\), use \(.99(.425)>.420\).

For the first claimed price use §4, \(B_2=0\). Then \(B_0<.720338,\ B_1>.210232,\ d+(1-N_0)h<.079113\). After maximizing the j terms the result is bounded by
\[
 \frac{a_0^2}{a_0-.1512} Z-a_0 n
 \le -.059086+.034125D-.50R_+ .
\]
Here the coefficient of \(R_+\) before rounding is below \(-.5079\). This yields the first line without the \(\Delta\) term. But in \(B_0\) the terms
\(.09\lambda,\ (1.5+.015\mu)\lambda,\ .0324\lambda/(1+D)\)
can use actual \(\lambda\), saving at least \(1.63\Delta\) since \(1+D\le1.20\) (take the last term before bounding \(1/(1+D)\)). Likewise the mixed charge \(M_1\sqrt{d_0}\) is actually bounded by
\[
 .759\sqrt{d_0}\sqrt{\lambda/.29}\ \le\ (.759-1.30\Delta)\sqrt{d_0}.
\]

For the second price the same maximizing formula now has \(a_1=.99(2-2N_0-.75)=1.04544\) and \(.3024\) replacing .1512. Before replacing the factor \((1+D)^{-1}\) in the \(q_*\) term the resulting constant and slope, ignoring \(\lambda,\sqrt{d_0},R_+\), are
\[
 \begin{split}
 &2 A(0,Y_*)+.36q_*+\frac{a_1^2}{a_1-.3024}(.142)-a_1(.237)<1.84998,\\
 &2d+(a_1/.99)h+\frac{a_1^2}{a_1-.3024}\big[.354(.420)+.232\big]
      -a_1(.420)<.26774 .
 \end{split}
\]
Again the \(R_+\) coefficient is below \(-.50\). Now save \(.36q_*D/1.20\) in the linear term and \(.18\Delta+2.60\sqrt{d_0}\Delta\) from the \(2A\) and doubled mixed charges. This gives the stated bounds since \(1/\sqrt{1+D}\le1-.43D\) and for \(x=\sqrt D\) the maximum of \(.018x+.106x^2-1.518(.43)x^3\) is below .003. No summation of competing lower bounds for one slack is required.