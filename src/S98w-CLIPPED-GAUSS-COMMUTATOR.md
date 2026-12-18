# S98w. A clipped Gauss commutator without logarithmic losses

The T45 selection of a diffuse region can be replaced by an eigenvalue clip. On **any** smooth compact Gaussian stationary convex hypersurface, put \(s=|A|,\ r_i=\kappa_i/s,\ \mu_i=r_i^2,\ K=|\nabla A|^2-|\nabla s|^2\) (intrinsic derivative). For \(0<\eta\le .01\) and \(\psi(t)=\min(t,\eta)\), interpreting zero-set expressions by zero,
\[
 E[s^4\operatorname{Var}_{\mu}\psi(r)]
 \le E[s^4\operatorname{Cov}_{\mu}(r,\psi(r))]
 \le (\tfrac12+170\eta^2) E K.                                  \tag{w.1}
\]
There is no lower support, pressure, rank, stability or pointwise curvature bound here. The order of limits in the usual diffuse cutoff proof is not needed. In particular one can take \(\eta\) of order \(d^{-1/4}\) in large dimension. This by itself is not a classification.

Use the T23 calculation, but put \(\varphi(t)=\psi(t)-\eta,\ D(t)=t\varphi(t)\), and
\[
 B_{ijkl}=A_{ik}D(A/s)_{jl}-A_{jk}D(A/s)_{il}.
\]
Subtracting \(\eta\) does not change the covariance; it makes D zero on all large entries. The tensor is homogeneous of degree one and Lipschitz at the origin, so weak differentiation suffices. Equivalently prove the formula first at generic \(\eta\) whose level is negligible for the eigenvalues of \(A/s\) (there are at most countably many exceptions), then use continuity. As usual \(s=0\) gives a zero contribution a.e. The first inequality is immediate by the two-copy formula since \(\psi\) is nondecreasing and 1-Lipschitz. In a principal frame the Gauss commutator gives
\[
 B_{ijkl}\nabla_i\nabla_j A_{kl}
 =\sum_{i,j}\kappa_i^2 \kappa_j D(r_j)(\kappa_j-\kappa_i)
 =s^4\operatorname{Cov}_{\mu}(r,\psi(r)).
\]
Write \(C_{ijk}=\nabla_i A_{jk}\), fully symmetric by Codazzi; \(g_i=\partial_i s=\sum_j r_j C_{ijj}\). Use \([j,l]\) to denote divided differences at \(r_j,r_l\), with the derivative at repeated arguments. The drift divergence \(\operatorname{div}_\gamma A=0\) gives
\[
 s(\operatorname{div}_\gamma D(A/s))_l
 =\sum_i r_i\varphi[i,l] C_{lii}-r_l D'(r_l) g_l,
\]
since \(D[i,l]-\varphi(r_l)=r_i\varphi[i,l]\) and \(\sum_i C_{lii}=\kappa_l X_l\), \(X=x^\top\). Hence integration by parts expresses the last expectation on the left of (w.1) as \(-E P\), where
\[
 \begin{split}
 P={}&\sum_{jkl} [r_kD[j,l]-D(r_l)]C_{jkl}^2\\
 &-\sum_i g_i\left[\sum_j r_j\varphi[i,j]C_{ijj}
          +r_i\sum_j r_j D'(r_j)C_{ijj}-r_i D'(r_i)g_i\right].
 \end{split}
\]
We show \(-P\le(.5+170\eta^2)K\). Terms with three distinct indices cost at most \(\eta\) times their part of K, since \(D\le0, |D'|\le\eta\). Group all other terms by singleton i in ijj, including iii. Set \(t=r_i,\ v_j=C_{ijj},\ N_i=v_i^2+3\sum_{j\ne i} v_j^2,\ K_i=N_i-g_i^2,\ \rho=(1+2t^2)/3\). Then \(g_i^2\le\rho N_i\), and the same bound holds for the square of \(\sum_j r_j\varphi[i,j]v_j\). The first line of P has coefficients
\[
 tD'(t)-D(t)\ge0\quad(j=i),\qquad
 tD'(r_j)+2r_jD[i,j]-D(t)-2D(r_j)\quad(j\ne i).
\]

If \(t\le10\eta\), the second coefficient is at least \(-12\eta^2\), since a negative divided difference requires both arguments to be below \(\eta\). This first line costs at most \(4\eta^2 N_i\). In the second line use also \(|\sum_j r_jD'(r_j)v_j|\le\eta\sqrt{\rho N_i}\) and \(|tD'(t)|\le\eta^2\); thus
\[
 -P_i\le[\rho+(4+11\rho)\eta^2]N_i
       \le(.5+170\eta^2) K_i
\]
by \(\rho\le(1+200\eta^2)/3\). If \(t>10\eta\), only \(j\ne i\) can contribute in the bracket; \(\varphi[i,j]\le1/9\), \(D[i,j]\ge0\). Consequently
\[
 -P_i\le\eta\sum_{j\ne i}v_j^2+
       (\eta+1/9)\sqrt{1-t^2}|g_i|\Big(\sum_{j\ne i}v_j^2\Big)^{1/2}
 \le .2 K_i,
\]
using \(K_i\ge 2\sum_{j\ne i}v_j^2\), \(K_i\ge(2/3)(1-t^2)N_i\). This also handles \(t=1\). Summing proves (w.1).

**A useful deterministic version.** Write \(M=EA,\ m=|M|>0,\ V=E|A-M|^2\) using ambient matrices. If \(\|M\|_{\rm op}\le\eta m/4\), then
\[
 \big|M^2-\theta M\big|
 \le\sqrt{(.5+170\eta^2)E K}+10 V,\qquad
 \theta=\operatorname{tr}M^3/m^2 .                                  \tag{w.2}
\]
In fact set \(B_0=A\min(A,\eta s)\), \(\ell=A:B_0/s^2\) with zero value at zero. Pointwise \(s^4\operatorname{Var}_\mu\psi=|B_0-\ell A|^2\). The degree-one function \(\ell(A)=\sum_i r_i^2\min(\kappa_i,\eta s)\) has Lipschitz constant \(\le4\eta\): along diagonal variations differentiate \(r_i\) at cost \(2\eta\), the unsaturated \(\kappa_i\) at cost \((\sum_{r_i<\eta}r_i^4)^{1/2}\le\eta\), and the saturated \(\eta s\) at cost \(\eta\). Use spectral perturbation or the symmetric eigenvalue distance inequality. By Cauchy, \(|E\ell(A-M)|\le4\eta V\). Also \(|EA^2-M^2|\le V\). If \(s\ge m/2\), \(\operatorname{tr}(A^2-B_0)\le4|A-M|^2\) by the spectral distance inequality on the clipped eigenvalues, which exceed twice the largest eigenvalue of M. If \(s<m/2\), use \(s^2\le |A-M|^2\). Thus \(|EB_0-M^2|\le5V\). Take the expectation of \(B_0-\ell A\), project off M, and apply (w.1).
