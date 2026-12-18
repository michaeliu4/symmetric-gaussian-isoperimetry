# B148. The skew-tilt direction gain under smaller absolute dilation defects

Use the actual T133 contact in R165, R172–173 and the **universal** part of S98zzf at \(.20\le b\le.22\), i.e. \(Z\prec.70M\), \(\operatorname{Sym}(SM^{-1})\succeq.075I\), and its angular identity (F.1). The relative part of that result is not assumed below \(L_0=.10\). The following author-exact table extends its proof at lower absolute dilation defects. The third column is a lower multiplier in T149/B146's **positive** normalized direction \(c/\sqrt t\), and the last column bounds \(L_0/T\).
\[
\begin{array}{c|rrr}
 L_{\min}\ \ (L_0\ge L_{\min})&
 \operatorname{tr}\mathcal R/\Lambda>&\text{multiplier}>&L_0/T<\\\hline
 .010&.105&1.0478&1.077\\
 .020&.167&1.0751&1.023\\
 .035&.194&1.0868&1.001\\
 .050&.205&1.0916&.992\\
 .075&.213&1.0952&.986
\end{array}
\]
For \(L_0\ge.10\) prefer S98zzf's stronger original row. There is no result here as \(L_0\to0\) and no integrated price closure.

**Retain the support aperture in the radial tail.** With \(L_0\ge L_{\min}\), R173 gives \(a\le a_+=.22(1-L_{\min}/1.787-.118\cdot.04)\), \(B\le B_+=.22a_+\), and \(\Lambda\ge\lambda_0=.04L_{\min}\). For each row directly use the exact order-21 radial recurrence of S98zze at \(\epsilon_+=a_+^2\). Its bound after division by \(\epsilon\) is convex by expansion into nonnegative powers plus \(c/\epsilon\); take the two endpoints \(.01,\epsilon_+\). Thus use the same tail cut \(t_0=1.7^2\) and the exact one-variable maxima \(\sup(t-t_0)_+^k/t^{21}\), \(k=1,2\). Use these with \(\lambda_0\) to bound the negative tail in \(\mathcal H-1\) and the two variance costs \(V=E(w-1)^2\) and \(E r_f^2\), all relative to \(\Lambda\). The tilt \(w,\mathcal H\), and linear coefficient \(A_0=.206255\) are unchanged from S98zze–f.

**Use the same angular estimate.** Suppose \(\rho=\operatorname{tr}\mathcal R/\Lambda\le\rho_*\), with \(\rho_*\) the proposed lower bound in the table. Put \(\tau=.154,\ D=1+\rho,\ \Gamma=b^2\operatorname{tr}(C_0SC_0^\top)/\Lambda\) as in S98zzf. With \(\sigma_+=B_+-.073(.20)\) its exact trace expansion gives
\(d\le\Gamma+\sigma_+\rho-\lambda_0D\), \(\Gamma\le\tau D\). At \(D_*=1+\rho_*\), set \(\Gamma_*=\tau D_*\). The table bounds \(d\) above by \(.25\), so in (F.1) the correction \(\Lambda D(d/2-.875DQ)\) is nonpositive. Applying the same ordinary covariance square as S98zzf yields
\[
 (2+\sqrt2)s\le \Gamma+\sigma_+\rho-\lambda_0D+
               \sqrt{1.5\tau(D-\Gamma)}
 \le \Gamma_*+\sigma_+\rho_*-\lambda_0D_*+
               \sqrt{1.5\tau(D_*-\Gamma_*)}.
\]
For the second step the expression increases through \(\Gamma=\tau D\) (because \(D-\Gamma\ge1-\tau\)); after this substitution it is increasing in \(D\). The nonnegative factor \(b^2Eg^2/\Lambda\) is bounded by \(\Gamma_*-\lambda_0\), using \(D\ge1\). Now (E.1) before bounding the mixed term gives
\[
 \rho\ge .3264-\frac{D_w^2 E(t-t_0)_+^2/\epsilon}{2\Lambda}
        -\tau V/\Lambda-
        2\left[A_0 s+
               \sqrt{(E r_f^2/\Lambda)(b^2Eg^2/\Lambda)}\right].
\]
Here \(D_w=.32704\) is the slope of the tangent tail of \(f=1-w\). The exact script checks that each row's right-hand lower bound exceeds \(\rho_*\), by at least .00258, using only the algebraic bounds just stated. Thus \(R/\Lambda>\rho_*\). As in S98zzf and B146, \(\operatorname{tr}(\mathcal K(Z)-S)\ge(1+.075b)^2R\); consequently the multiplier is at least \(G_*=\sqrt{1+(1-B_+)^2(1.015)^2\rho_*}\), and \(L_0/T<1/[(1-.154)G_*^2]\). The companion evaluates these strict signs by rational arithmetic and directed integer square roots.


Independent cold pass: Stability rederived the five rows and independently checked their strict margins.
