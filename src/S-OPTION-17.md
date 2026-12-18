# S-OPTION-17. Center the derivative and the weak-axis price on the same column (.18)

**Conditional only** at the ordinary positive T133/T240 core through \(0<b\le.18\). Use S-OPTION-15/16 and T259, T260, with their notation. No extra rank, small pressure or spare-line argument. Write \(\kappa=\mathrm{tr}C_0/\epsilon,\ d_0=D/(1+D),\ \epsilon=b^2D,\ j=E(\theta-a)^2/\epsilon\). The two rows are independent conditional estimates, **not** an assertion that A already implies B.
\[
\begin{array}{c|ccccc|cc}
 & D\le&t\le&\gamma\le&\lambda\le&\kappa\le&D<&\kappa<\\\hline
 A&.264&.617&.604&.31&1.27&.240&.741+.802\sqrt{d_0}+.012D-.184D^2\\
 B&.200&.610&.580&.29&1.20&.201&.679+.766\sqrt{d_0}-.030D
\end{array}
\]
The last column is respectively below 1.087 and .986. Both have \(y>.80,\ 1-y>.575\gamma D\). In B the normal bound is also \(<.70+.80\sqrt D-.12D\).

## 1. Preliminary prices

With \(g=.495,\ e=.0324\kappa_0\) using the input \(\kappa_0\), the U floor of S-OPTION-16 holds even at \(\lambda D=.31(.264)\). Use S-OPTION-16 §1 once on A (also covers B) with \(\ell_0=.46,\ \omega=.168,\ \rho=.323,\ w=.364,\ \zeta=.034,\ u=.038\). The two translated cubic margins exceed .00337 and .000109, the required w and u are below .36055 and .03698. With \(C=.146\), \(H_1>.811,\ P_2>.7033\), and \(z(1-z)\ge (g-1.505 e)H_1^2/2>.1425\), hence \(z>.17\), so the retained price gives \(\ell=.575\).

Keep y in BOTH sides of the unshifted pencil comparison:
\[
 \frac{(g-ye)^2D}{y-g(1+D)}\le\delta\le\gamma-g+(2y-g)e,\qquad
 \delta=\frac{I((x-gb)(x-a)^2)}{bD}.
\]
These are the unweakened R247/G297 identities, using \(e\ge c/D\). If \(D\ge.24\) take \(y_0=1-.138\gamma\ge y\). Then
\[
 [\gamma-g+(2y_0-g)e](y_0-1.24g)-.24(g-y_0 e)^2\ge0 .
\]
But this expression increases (derivative \(>.25\) for \(0\le\gamma\le.604\)) and is \(<-.00049\) at .604 with \(e=.0324(1.27)\). Thus \(D<.24\). T260a now applies: if \(y\le.80\), there with \(g'=.496\) the improved estimate \(\delta\le.604-.496+(1.60-.496).0324(1.27)=.153427392\) gives \(D<.16054\) instead of .164. The rest of its comparison is unchanged.

## 2. Conditional moments and the translated shape

Here and throughout use the rowwise ceilings \(D_m=.24,.20\), \(K=1.118,1.104\), \(m_*^2=.959,.960\) (bounds on \(m^2\), not m). Use \(\ell=.575,.46\) respectively. We record the following moments and constants for reproducibility:
\[
\begin{array}{c|rrrrrrrrr}
 &r&J&q_*&H&j_*&Y_*&A_p&\omega&P_0\\\hline
 A&.218&1.045&.570&.745&.787&1.61&.993&.164&.144\\
 B&.212&1.024&.546&.734&.740&1.54&.973&.141&.126
\end{array}
\]
Here \(r\) bounds \(E\theta/m\), \(J\) bounds \(\mathcal J(\theta)/\epsilon\), \(q_*\ge\sqrt{\lambda_0 J}\), \(H\ge |E\theta-a|/(bD)\), \(j_*\ge j\). Use \(t_0,\gamma_0,\lambda_0\) for the input bounds. As in R253 §1,
\[
 \begin{split}
 m^2&\ge1-.0324[1+D_m(2\lambda_0+.37/.967)]>m_*^2,\\
 r&\ge .18[1+D_m(t_0+.18\sqrt{2.18t_0\lambda_0})/.967]/m_*,\\
 J&\ge(\chi t_0+.18h)[1/.8875+r^2/(\chi\cdot.967)],\\
 \chi&=108/9.7^2+7r^2/3,\quad h=\lambda_0+\sqrt{.37\lambda_0/.967},\\
 H&\ge(t_0+.18q_*)/.967,\quad
 j_*\ge(\sqrt{J/2}+.18(1+D_m H)\sqrt{\lambda_0/2})^2+D_mH^2 .
 \end{split}
\]
S-OPTION-16 §2 uses
\[
 A(j,Y)=1.3055t_0+.09(1.68 j+\lambda_0)+.0162(H+Y)+.0017.
\]
Indeed with \(\mu=1.29,1.3055\) respectively, \(\mu m^2(1+D)/(2y)\le1\) since \(1.29(1.24)<1.60\). For the pressure square-root costs use
\[
 \frac{(.09\sqrt{\lambda_0/.967}+\mu(.18)r\sqrt{\lambda_0/1.934})^2}
 {4(.8055-(.126\mu)^2/2)}<.0017 .
\]
Thus \(Y_p,\mathcal J(\Psi)/(2\epsilon)\le A(j,Y)\) in the notation of S-OPTION-16. At \(j_*,Y_*\) it is \(\le A_p\); the ordinary test \(U_Y\) there gives respectively \(<1.594,1.523\), so \(Y<Y_*\).

For the translated shape, use S-OPTION-16 §1 with the last two columns. As in R254, \(\rho=\|U\|\le a+P_0\), since for \(.80\le y\le1\)
\[
 K(1-eD_m)>1+(.18+P_0)^2,\qquad
 (P_0+b(y-g))(P_0-b y\omega)^2>(1-g)K b\omega^2.
\]
The second comparison follows by logarithmic concavity in y and monotonicity after division by b; its margins at \(b=.18\) exceed .000149 and .0000258 respectively. Therefore \(\|\Sigma^{-1}\|\le K\). Let \(B_m=F\Sigma^{-1}-aI,\ L_0=M(I-N)^{-1},\ f=\nu^\top B_m\nu,\ c=\operatorname{tr}C_0\).
As in R249, for \(\chi_0=1.009 K(.18+P_0)/2\),
\[
 \|B_m^\top-B_m\|\le\chi_0c,\qquad
 \|B_m-(U-aI)\|\le\chi_0 c/2<.001 .
\]
In particular \(\|B_m\|\le P_0+.001,\ \|N\|\le1.009(.18+P_0)^2+eD_m<N_0,\ \|L_0\|\le.18+P_0+.001+.18 e D_m/(1-N_0)<L_*\) with the constants below.

## 3. Center an operator only inside the tangent error

Put \(n=E|B_m\nu|^2/\epsilon,\ Z=E f^2/\epsilon,\ \sigma^2=\operatorname{Var}(f)/\epsilon,\ \mathcal E=E|A_{\rm shape}-L_0\Pi|^2\). Use
\[
\begin{array}{c|rrrrrr|rr|rrr}
 &N_0&L_*&u&n_0&v&F_*&s_1&s_2&z_0&z_1&z_2\\\hline
 A&.117&.329&.64&.234&.245&.310&.42&.32&.170&.392&.250\\
 B&.103&.310&.61&.235&.215&.279&.38&.30&.151&.365&.237
\end{array}
\]
By R248 §2 the expected f divided by \(bD\) equals
\(g(1-c/D)+\delta-yc/D+B_m:C_0/(bD)\).
It lies between zero and
\(\gamma_0+(1-2g)e+(P_0+.001).18\kappa_0<u\).
Also
\[
 n\ge g^2(1-e)+2g\delta\ge n_0+.403 D,
\]
as in S-OPTION-14. Thus
\[
 (1+m_*^2)\sigma^2\le E|\nabla f|^2/\epsilon+v\sigma,
\quad
 v\ge2\sqrt{\lambda_0+.37/.967}\max(P_0+.001,.18(1-g)+.001+.18 uD_m),
\]
by ordinary even stability using the lower and upper endpoints of \(f-Ef\).

To estimate the derivative keep \(2L_0\Pi B_m\nu\) unchanged. Use \(\|L_0\|\|B_m-B_m^\top\|\) for its skew correction. On the **error** \(A_{\rm shape}-L_0\Pi\), subtract the scalar midpoint of \([-.18(1-g),P_0]\) from \(\operatorname{Sym}B_m\), since this error kills \(\nu\). Hence
\[
 \|\nabla f\|_2/\sqrt\epsilon\le2L_*\sqrt{n-Z}+F_*,
\quad
 F_*\ge [P_0+.18(1-g)+.002]\sqrt{Y_*}+L_*\chi_0\kappa_0(.18)\sqrt{D_m}.
\]
Here \(\mathcal E/\epsilon\le Y\). Taking tangents in \(\sigma^2\) at \(s_1^2\) and \(n-Z\) at \(s_2^2\), and \(Z\le\sigma^2+u^2D\), gives
\[
 Z\le z_0+z_1(n-n_0)+z_2D.
\]
For verification divide the three coefficients
\(F_*^2+2L_*F_*s_2+vs_1/2+n_0 h_1,\ h_1,\ u^2 h_2\)
by \(h_1+h_2\), where \(h_1=4L_*^2+2L_*F_*/s_2,\ h_2=1+m_*^2-v/(2s_1)\).

## 4. Joint prices

Write \(\zeta_N=E|(\theta I-L_0)\nu|^2/\epsilon,\ h=99(.0324\kappa_0)^2N_0/(1-N_0)^2,\ d=2.13(.0324)\kappa_0^2\).
R246.2 and R252 §3 give
\[
 Y\ge\mathcal E/\epsilon+(1-N_0)\zeta_N,\quad
 \mathcal E/\epsilon\ge\kappa+\gamma-\lambda-dD,\qquad
 \zeta_N\ge.99(j+n-2\sqrt{j Z})-hD .
\]
For the last bound use \(L_0=F\Sigma^{-1}-bC_0(I-N)^{-1}\) and the same normal comparison as in R252.

In S-OPTION-16 §2 use the signed test with coefficient \(\mu\) instead of .97, and .030 instead of .040. Put \(p_0=g-1.505e,\ p_1=(g-e)^2/(1-g)\). Since \(\gamma\ge p_0+p_1D[1+D(g+\ell p_0)/(1-g)]\), take the tangent to
\(\mu X-\gamma\le\mu\sqrt{\gamma/2}-\gamma\)
at \(p_0\). With
\[
 \begin{split}
 B_0&=(1.3055-\mu)t_0+.09\lambda_0+.0162(H+Y_*)+.0017
 +(1.5+.015\mu)\lambda_0+.18(q_*+.18\lambda_0)-.09\mu m_*^2 q_*+\mu\sqrt{p_0/2}-p_0,\\
 B_1&=(1-\mu/\sqrt{8p_0})p_1+.18(q_*+.18\lambda_0)/(1+D_m)
       -.0162\lambda_0(2H+j_*),\\
 M_1&=\sqrt{2\lambda_0 A_p[1+.0324(2D_mH+(1+D_m)j_*)]},
 \end{split}
\]
this gives
\[
 Y-\gamma+\lambda\le B_0+.1512 j+M_1\sqrt{d_0}-B_1 D-B_2D^2
\]
with \(B_2=.184,0\), respectively. Here \(X\) is the signed shell of T259; \(1/(1+D)\le1-D/(1+D_m)\) was used only on the scalar trace term. The coefficients satisfy
\(B_0<.76471,.72481;\ B_1>.20460,.20351;\ M_1<.802,.766\).
Take \(a_0=.99(1-N_0)\). Maximizing the j terms gives at most
\[
 \frac{a_0^2}{a_0-.1512} Z-a_0 n \le
 \begin{cases}
 -.02486+.07894D & A,\\
 -.04707+.05321D & B
 \end{cases}
\]
by §3 and the lower endpoint for n. Add \([d+(1-N_0)h]D\), whose coefficient is below .13647,.11854. This proves the claimed \(\kappa\) bounds.

For use at the weak-axis step in B, define
\(U_*=\mathcal Q(\Psi-E\Psi)/\epsilon+2\kappa+2(\gamma-\lambda)\).
Then
\[
 \begin{split}
 U_* &\le1.825+.340D+1.10\lambda+1.532\sqrt{d_0},\\
 U_*+1.50\zeta_N&\le2.10+1.10\lambda+1.50\sqrt D .
 \end{split}
\]
Indeed as in G303 §2, for \(\xi=0,1.50\), and \(a_1=.99(2-2N_0-\xi)\),
\[
 \begin{split}
 U_*+\xi\zeta_N\le {}&
 2 A(0,Y_*)+.3024 j+1.10\lambda+.36q_* /(1+D)+2 M_1\sqrt{d_0}\\
 &+[2d+(a_1/.99)h]D-a_1(j+n-2\sqrt{jZ}).
 \end{split}
\]
This is Cauchy for \(\mathcal J(P,\Psi-pE\Psi)\) after splitting \(E\Psi\) at \(aI/(1+D)\); use \(|E\Psi|^2+2(.18)^2<1.10\). At \(\xi=0\) maximize in \(\sqrt j\) as above with \(a_1,.3024\) replacing \(a_0,.1512\) (constant \(<1.82440\), slope \(<.33954\)). At \(1.50\), \(a_1=.29106<.3024\) so substitute \(j=.740\) and
\[
 j+n-2\sqrt{jZ}\ \big|_{j=.740}
 \ge .740+n-1.924(Z+.20)\ge .299-.740D.
\]
Use \((1+D)^{-1/2}\le1-.43D,\ (1+D)^{-1}\le1-D/1.20\). The resulting bound after subtracting \(1.10\lambda+1.50\sqrt D\) is at most \(2.057+.032\sqrt D+.262D-.658 D^{3/2}<2.10\) by differentiation. All these comparisons use the same centered test, not separate copies of its slack.