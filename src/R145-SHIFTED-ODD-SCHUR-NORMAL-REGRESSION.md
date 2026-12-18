# R145. Shift the odd spectrum before taking the Schur price

There is a stronger version of R144, already implicit in its decomposition. Let \(\Sigma_x=Exx^\top=I-M+bT\), and let \(0<\sigma\le\lambda_{n+1}-1\). For a nonround core,
\[
 \boxed{\quad
 S\succeq
       [(\sigma G)^{-1}+(bMT^{-1}M+\sigma M)^{-1}]^{-1}
       \succeq \sigma C_\nu,\qquad
 C_\nu=M-T\Sigma_x^{-1}T .
 \quad}                                                              \tag{145.1}
\]
The first term in brackets is R144's, but the second inverse now includes \(+\sigma M\). Consequently
\[
       b(\operatorname{tr}MT^{-1}M-D)
        \ge\sigma E|\nu-T\Sigma_x^{-1}x|^2,\qquad D=(1-Q_0)/b.          \tag{145.2}
\]
This controls the least-squares normal fit, rather than fitting via the orthogonality to normals used in h.

Indeed for \(f=h_e\) use \(f=f_H+x\cdot v\) as in R144. Then
\[
       e^\top S e\ge\sigma E(f-x\cdot v)^2+b v^\top T v.
\]
Dropping the last term and minimizing over v already gives the second lower bound, since subtracting any fixed linear function from \(\nu_e\) does not affect the least-squares residual. Keeping the last term and minimizing gives
\[
 S\succeq\sigma G-\sigma^2 B_0 V_x (bT+\sigma\Sigma_x)^{-1}V_x B_0^\top .
\]
As \(B_0 V_x B_0^\top=G\) and \(B_0 T M^{-1}T B_0^\top=M\), this is the asserted parallel sum. Equivalently, direct Schur complementation in the shifted odd operator \(-D_\gamma-1-\sigma\), whose negative index is n and whose x block is negative definite, gives
\[
             N-(1+\sigma)M+(bM+\sigma T)(bT+\sigma\Sigma_x)^{-1}
                          (bM+\sigma T)\succeq0.                        \tag{145.3}
\]
The same decomposition works at a round core in the noninverse forms, with zero regression residual.

**Internal review.** The coordinator checked the minimization and covariance congruence. This strengthens the R144 necessary condition; no direct profile exclusion is claimed.
