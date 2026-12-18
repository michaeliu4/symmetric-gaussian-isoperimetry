# S-OPTION-31. Tangential regression replaces the entire mixed-variance price

**Geometric alternative only.** Work on a smooth compact strictly convex symmetric stationary core, \(b>0\), with ordinary even stability, and use V277, V278 and G306 notation. No small pressure or rank bound is needed for the identities. For the last estimate suppose \(0<b\le.25\). This note does not assert an exclusion.

Write \(P_Y\) for the orthogonal projection onto position (componentwise), \(F=E\nu Y^\top=EA+bN,\ N=E\nu\nu^\top,\ \Sigma=EYY^\top,\ B_0=F\Sigma^{-1},\ C_0=N-B_0F,\ c=\operatorname{tr}C_0,\ e=\nu-B_0Y,\ \Delta=N-aF\). The tangent projection is \(\Pi=I-\nu\nu^\top\). Define
\[
 \tau=\min_{X:F=1} E|\Pi XY|^2,\qquad
 \tau_s=\min_{M=M^\top,\ M:F=1} E|\Pi MY|^2 .
\]
Both minima exist by finite-dimensional least squares; zero values are allowed.

## 1. Project a scalar field out, exactly

For every real h,
\[
 \inf_{E\xi=0}\|(I-P_Y)((h-\xi)\nu)\|_2^2
             = h^2\frac{\tau}{1+\tau}.                          \tag{31.1}
\]
The scalar fields are even; allowing all centered fields changes nothing. Indeed optimize jointly over \(\xi,X\) the squared distance from \((h-\xi)\nu\) to XY. The normal component is minimized at \(\xi=X:F-\nu^\top XY\), and gives \((h-X:F)^2\), while the tangent component is independent of \(\xi\). Now minimize \((h-u)^2+u^2\tau\). Thus no uniform variance bound for arbitrary \(\nu^\top XY\) is required.

In particular for V277's \(H=(h_c-\tau_cP)\nu+bt\Pi G\nu\), \(G=NF^{-1}-aI\), \(f=\nu^\top G\nu\), move \(bt(f-Ef)\) into the centered scalar weight. Since \(P_Y^\perp G\nu=Ge\), the rebate satisfies
\[
 \frac{M(\mathbf C)}{2\epsilon}\ge
 \frac{\sigma}{2+\sigma}
 \left[|h_c-btEf|\sqrt{\frac{\tau}{(1+\tau)\epsilon}}
                  -b|t|\|G\|\sqrt{\kappa}\right]_+^2 .           \tag{31.2}
\]
This replaces, not adds to, earlier mismatch prices. The parity norm itself has not changed.

## 2. Skew maps are almost orthogonal to symmetric maps

Let \(J^\top=-J\). Gaussian divergence of \(\Pi JY\) gives
\[
 E\langle\Pi JY,\Pi MY\rangle
      =-\frac b2 E[(\nu^\top JY)(Y^\top MY-EY^\top MY)].
\]
If \(E(\nu^\top JY)^2\le \eta E|JY|^2\) on the skew subspace with \(0\le\eta<1\), then
\[
 \tau\ge\left(1-\frac{b^2\eta}{1-\eta}\right)\tau_s .           \tag{31.3}
\]
Indeed \(J:F=0\) and even stability gives \(\operatorname{Var}(Y^\top MY)\le4E|\Pi MY|^2\); complete in \(\|\Pi JY\|_2\). A dimension-independent choice is
\(\eta=\|\Sigma^{-1}\|(D-v)/(2a^2)\), when below one, since \(v=E(au-1)^2\), \(X_{\tan}=\Pi Y\) has mean square \((D-v)/a^2\), and \(\|J\|^2\le |J|_{\rm HS}^2/2\). One may instead use the centered estimate (26.1), or its improvement (26b.2), restricted to skew J. Here (26.1) and (26b.2) denote identities/inequalities before inserting any numerical gates; (26b.2) does not require \(F:\Delta\ge0\) on skew J since \(J:F=0\).

## 3. Eliminate the symmetric fit in one quadratic

Put \(u=.186,\ p_*=u-(1-u)^2/4,\ l=u^2b^2/(8p_*),\ \sigma_0=\lambda_{\min}((1-l)\Sigma-N)\). Assume \(\sigma_0>0\). For every real \(s\), set \(B_m=B_0-aI,\ \delta=b/4+s\). Then
\[
 \boxed{\ (1+u-l)\tau_s \ge
 (1-l)c-E|B_m\nu|^2+2\delta B_0:\Delta-s^2
 -\Lambda/2-\frac{|B_mN-\delta\Delta|_{\rm HS}^2}{\sigma_0}.\ }       \tag{31.4}
\]
In the last term one can use the identity
\[
 B_mN-\delta\Delta=
 S(U-aI)U(U-\delta I)S+(B_m-\delta I)C_0,\quad
 S=\Sigma^{1/2},\quad U=S^{-1}FS^{-1}.                               \tag{31.5}
\]
In particular the correction is a spectral polynomial at the **same** small normal scales as the fit, not a generic variance of a mixed position product.

To prove (31.4) take a minimizing symmetric M. The derivation of V278 (278.2) uses only symmetry; for \(M:F=1\) substitute \(n=1-\nu^\top MY\), \(En=0\), \(f=\nu^\top M\nu,\ H=Y^\top MY,\ Q_n=bM:\Delta-\Lambda\). Here \(d_M=E|(M-aI)\nu|^2-(M:\Delta)^2\).
Apply the S27 §2 centered completion:
\[
 \operatorname{Cov}(H,f)-\operatorname{Var} f
 \le u[\operatorname{Var}H+\operatorname{Cov}(H,f)]-p_*\operatorname{Var}H
 \le2u\tau_s+2l E n^2.
\]
The last step uses \(\operatorname{Var}H+\operatorname{Cov}(H,f)=2\tau_s-b\operatorname{Cov}(H,n)\).
Thus
\[
 (1-l)E n^2\le E|(M-aI)\nu|^2-(M:\Delta)^2
                     - b M:\Delta/2+\Lambda/2+u\tau_s .
\]
Set \(Z=M-B_0\). By regression \(E n^2+\tau_s=c+E|ZY|^2\). Retain \((M:\Delta)^2\ge2s M:\Delta-s^2\). The Z-dependent remainder in the resulting lower estimate for \((1+u-l)\tau_s\) is
\[
 \operatorname{tr}Z[(1-l)\Sigma-N]Z^\top-2Z:(B_mN-\delta\Delta).
\]
Completing this unrestricted square proves the claim. Expanding \(N=S U^2 S+C_0\) proves (31.5). No skew pricing was used in (31.4), and no symmetry of \(B_0\) was assumed.
