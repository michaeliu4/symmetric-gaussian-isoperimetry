# R277. Project the coefficient of the fluctuating derivative, not just the derivative

Use R276 notation, \(P=I-S,\ C=MP^{-1},\ Q=\operatorname{tr}Z\), and
\[
 \mathcal U=Z-MP^{-1}M,\quad U_0=\operatorname{tr}\mathcal U,\qquad
 \Gamma=b\,\operatorname{tr}[(S-aF)F^{-1}(S-aF)]=\Lambda+\operatorname{tr}\mathcal R
\]
in the notation of R193. Here \(\Gamma\) is the scalar pressure inverse deficit, not the local curvature tensor. The bound is valid at any of these contacts where \(N=\|S\|\le .356,\ b\le .254\). Let \(m(N),c(N)\) be given by R276's formula regardless of whether \(N\ge .14\). For every constant ambient matrix \(L\ne0\), put
\[
 c_*=\max\{a,c(N)\},\qquad
 D_0=a^2+(2a+c_*)\Gamma/b,\qquad
 J_0=\frac1{D_0}+\frac1{Q-U_0}.
\]
Then
\[
\boxed{\quad
 \frac{\sqrt{\operatorname{Var}(L:A)}}{|L|}
 \le\max_{0\le h\le \min\{\sqrt N c(N),\ J_0^{-1/2}\}}
         \left[h+\sqrt{U_0}\sqrt{1-J_0 h^2}\right]
 \le \sqrt{U_0+1/J_0} .\quad}                                          \tag{277.1}
\]
All absolute matrix norms without double bars are Frobenius; the maximum is at the smaller of \(\sqrt N c(N)\) and \(1/\sqrt{J_0(1+J_0U_0)}\). No symmetry or commutation of \(L\) and the moment matrices is assumed.

### 1. Residual and projection

Normalize \(|L|=1\). Write \(W=A-C\Pi\), \(\Pi=I-\nu\nu^\top\). Thus \(EW=0,\ EWW^\top=\mathcal U,\ W=W\Pi\). Take a centered unit real test g and \(T_g=E g\nu\nu^\top,\ h=|C:L T_g|\). We have
\[
 |E g L:A|\le h+\sqrt{U_0}
       \sqrt{1-Eg^2|L\nu|^2-|L T_g P^{-1/2}|^2}.
\]
Indeed project \(gL\Pi\) off the constant-matrix tangent fields \(B\Pi\), to which W is orthogonal: the projection removed is exactly \(-L T_g P^{-1}\Pi\). Moreover
\[
 h^2\le E g^2|L\nu|^2 \operatorname{tr}C S C^\top,\qquad
 h^2\le |L T_g P^{-1/2}|^2 (Q-U_0)
\]
by the two Cauchy estimates for \(E g (L\nu)\cdot C\nu\), using \(|CP^{1/2}|^2=Q-U_0\). Also
\[
 h^2\le E|\nu^\top L^\top C\nu|^2\le E|L^\top C\nu|^2
       \le\|C\|^2 N\le c(N)^2 N .
\]
For the last step, R276 gives \(M\preceq m(S)\), and m is increasing through N.

### 2. The trace cost is third order in a directional quotient

Work in an eigenbasis of S with diagonal \(s_i\). Since both \(m(s)\) and \(s/(1-s)^2\) are increasing on this range, the eigenvalue trace bound gives
\[
 \operatorname{tr} C S C^\top=\operatorname{tr}(S P^{-2} M^2)
 \le\sum_i s_i\, c(s_i)^2.                                                 \tag{277.2}
\]
Indeed arrange both spectra in decreasing order. The trace is at most the sum of the paired products, since the squared change-of-basis entries are doubly stochastic; then each ordered eigenvalue of M is at most the corresponding \(m(s_i)\) by R276. This does not use operator monotonicity of squaring.

Set \(f_i=F_{ii},\ t_i=s_i/f_i\). Then \(c(s_i)\le t_i,\ \sum f_i=1/a,\ \sum f_i(t_i-a)=0\), and
\(\sum f_i(t_i-a)^2\le\Gamma/b\) by diagonal Cauchy. But
\[
 t\min(t,c_*)^2\le t^3+(c_*-t)(t-a)^2
 =a^2 t+2a^2(t-a)+(c_*+2a)(t-a)^2,\qquad t\ge0 .
\]
For \(t\ge c_*\) the difference is \((t-c_*)[t(t+c_*)-(t-a)^2]\ge0\). Multiplying by \(f_i\), summing and using (277.2) proves \(\operatorname{tr} C S C^\top\le D_0\), hence (277.1). The two charges inside \(J_0\) are additive by orthogonal projection; they must not be charged again in another use of the same residual.

This is a variance estimate for a directional payment, not a pressure exclusion.