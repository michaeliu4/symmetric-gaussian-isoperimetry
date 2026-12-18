# B146. The tilted normal defect strengthens the directional test itself

**Scope.** Use the actual T133 maximizing contact in R165/R172–173 at \(.20\le b\le.22\). Let \(S=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ D=M-bZ,\ B=ab,\ Q=Eq,\ \Lambda=1-B-Q,\ L_0=\Lambda/b^2,\ \Delta=a\operatorname{tr}D=1-B(1+Q)\). Reserve \(P\) for an arbitrary ambient test matrix. Define
\[
 W_*=\sup_{P:D=0}\frac{(P:Z)^2}{\operatorname{tr}(PDP^\top)},\qquad
 \mathcal K(Z)=Z+bZD^{-1} Z,\qquad \mathcal R=Z-S+bSF^{-1}S .
\]
Then, exactly,
\[
                       b\Delta W_*=\Lambda+\Delta\,\operatorname{tr}(\mathcal K(Z)-S).
\]
Indeed the Riesz vectors in the \(D\) inner product are \(ZD^{-1}\) and \(I\). Subtracting the projection on \(I\) gives \(W_*=\operatorname{tr}(ZD^{-1}Z)-Q^2/\operatorname{tr}D\). Now use \(\operatorname{tr}(\mathcal K(Z)-S)=Q-1+b\operatorname{tr}(ZD^{-1}Z)\) and \(\Lambda-\Delta(1-Q)=-BQ^2\). No symmetry of \(P\) or commutation of the mean tensors is imposed; T149 uses all ambient matrices.

By the noncommuting inverse tangent in S98zzd §2, with the same matrix apertures checked in S98zze §3, \(\operatorname{tr}(\mathcal K(Z)-S)\ge1.008^2\operatorname{tr}\mathcal R\). If \(L_0\ge.10\), S98zze gives \(\operatorname{tr}\mathcal R>.168\Lambda\). Thus for T149's maximizing test \(L\), with \(c=L:Z\), \(t=\operatorname{tr}(LDL^\top)/(b\rho)\), and any valid positive \(\rho\le\lambda_{\min}(D/b)\),
\[
 \frac{c}{\sqrt t}> b\sqrt{\rho L_0/\Delta}\sqrt{1+1.008^2(.168)\Delta}
                  >1.0744\,b\sqrt{\rho L_0/\Delta}.
\]
For the final inequality, \(\Delta=(1-B)^2+B\Lambda\ge.9516^2\) and \(1.0744^2<1+.168(1.008)^2(.9516)^2\). This factor belongs to the **positive direction**, not to its separately estimated upper covariance charge. It can improve the associated negative cross term in the Gaussian norm by using the larger *lower* bound on \(c/\sqrt{t}\). The old upper \(c_+\) is unchanged. On a pressure/defect box use this only certified under \(l_- T_-\ge.10\) or independently \(L_0\ge.10\); else retain the old direction. There is no new pressure-strip exclusion.


Internal cold pass: Stability verified the Riesz ratio and the exact normalized gain.
