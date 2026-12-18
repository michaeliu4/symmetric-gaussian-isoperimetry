# R256-fit. A common ray for the .18 interior: the normal face

Assume the smooth positive T133 contact of S-OPTION-15/16 through \(0<b\le.18\), \(k\ge31\); use those notes, T259, T260 and their notation. Thus with \(\epsilon=b^2D,\ \kappa=c/\epsilon,\ \Psi=A+\theta\nu\nu^\top,\ Y=\operatorname{Var}\Psi/\epsilon\),
\[
 D<.366,\quad t<.685,\quad\gamma<.743,\quad\lambda<.453,\quad
 Y<2.10,\quad\kappa<1.71,\quad y>.70,\quad 1-y>.46\gamma D.
\]
Use the **same** dilation for all five nontrivial estimates. Let \(0\le z\le1\) and suppose
\[
 (D,\kappa,t,\gamma,\lambda)\le(d,k_0,t_0,\gamma_0,\lambda_0)
 =(.264+.106z,\ 1.27+.45z,\ .617+.070z,\ .604+.103z+.038z^2,\ .31+.145z).
 \tag{256.1}
\]
Here \(k_0\) is a scalar price, not angular energy or the integer rank. We show \(\kappa<k_0\) strictly. We record the simultaneous angular estimates for R257.

## 1. Uncentered and support-centered moments

Use the angular refinements of T251 §1, R253 §1 with .18, and denote \(w=t-EK_{\rm ang}/\epsilon\), \(r_\theta=E\theta/m,\ m=Es,\ J=\mathcal J(\theta)/\epsilon,\ h=\operatorname{Cov}(q,s)/\epsilon\). S-OPTION-15 gives \(w\le.37,\ m>.959,\ J\le 2.18t\) initially. Using S-OPTION-16 §2 gives
\[
 |E\theta-a|\le bDH,\qquad
 H=(t+.18\sqrt{\lambda J})/.967<.865,\qquad
 r_\theta\le .18(1+dH)/.959<.25 .
\]
Now \(108/9.7^2+7(.25)^2/3<1.294\), and by T251's triangle and Cauchy bounds
\[
 \begin{split}
 h&\le\lambda+\sqrt{.37\lambda/.967}\le\lambda_0+.345+.081z,\\
 J&\le(1.294 t+.18h)(1/.8875+.25^2/(1.294\cdot.967))\le1.09+.16z,\\
 \sqrt{\lambda J}&\le q_0=.584+.18z,\qquad H\le H_0=.753+.11z,\\
 j=\frac{E(\theta-a)^2}\epsilon
 &\le(\sqrt{J/2}+.18(1+dH)\sqrt{\lambda/2})^2+dH^2
 \le j_0=.84+.28z .
 \end{split}
\]
For the last line use \(\sqrt{J/2}\le.739+.055z,\ \sqrt{\lambda/2}\le.394+.093z\); this gives a convex polynomial with endpoints below .829 and 1.104. All root checks are by squaring.

Set \(C=E\Psi,\ V=\Psi-pC,\ Y_p=E|V|^2/\epsilon\). As in S-OPTION-16 §2,
\[
 Y_p\le1.3055t+.09(1.68j_0+\lambda_0)+.0162(H_0+2.1)
       +.09\sqrt{\lambda_0w/.967}-.8055w.
\]
In particular \(Y_p\le A_0:=1.015+.16z\), with room to include the .004 payment below instead of the w terms (the resulting endpoints are below 1.011,1.160).

## 2. Close the signed trace before the normal fit

Use S-OPTION-16 (1) at the current prices, but use 1 in place of .97 for the signed comparison, valid since \(m^2(1+D)\le1.37<2y\). Let \(v_0=EP^2/\epsilon\). T259 permits .030 in place of .040:
\[
 bm^2 E P(\theta-pE\theta)/\epsilon
 \le X-t+.030v_0+.126\sqrt{(\lambda-2v_0)w}
               +.18(.25)\sqrt{v_0w/1.934}.
\]
As usual \(X=y(\Xi+\Lambda-EP^2)/D\). Absorb the term with .126 by \((\lambda-2v_0)/2+.008w\) against \(v_0 Z_0\) as \(Z_0\ge1\); the other square roots of w, including the one in \(Y_p\), cost at most \(.080\sqrt w-.7975w<.004\). Use \(X-\gamma+\lambda\le1.00405/4\) by T223.1 as in S-OPTION-16. We get
\[
\begin{split}
 Y-\gamma+\lambda\le&
 A_0+\lambda_0 Z_0/2+.886Z_1+\lambda_0 A_0/1.772\\
 &+.18(q_0+.18\lambda_0)(.792-.062z)-.0827q_0
       -t_0+.015\lambda_0+1.00405/4,\\
 Z_0=&1+.0324d(2H_0+j_0),\\
 Z_1=&.209+.067z+.0324d(.54H_0+j_0).
\end{split}
\tag{256.2}
\]
Indeed \(d/(1+d)\le.209+.067z,\ 2d/(1+d)\le.54+ .001\) (use the actual \(D<.366\), so \(2D/(1+D)<.54\)). Bound \(|C-aI/(1+D)|^2\le Z_1 [D/(1+D)]/[d/(1+d)]\) by S-OPTION-16, using \(2D/(1+D)<.54\) in the error term. Use Young on the mixed square root with coefficient .886. Its resulting linear term in \(D/(1+D)\) has slope at least .886, dominating the slope loss \(.18(q_0+.18\lambda_0)\) of the ordinary trace. Thus use \(1/(1+d)\le.792-.062z\). The signed fraction removed at least \(.09(.959)^2q_0\) in the combined upper bound; use the nonnegative combined coefficient on \(\sqrt{\lambda J}\) before replacing by \(q_0\). For \(-t_0\) retain the linear contribution \(1.3055t\) in the first \(A_0\) until combining \(-t\).

The right side of (256.2) is convex by expansion. Its endpoint values divided by \(1-2.13(.0324)dk_0\) are less than 1.257 and 1.666. Since \(k_0[1-2.13(.0324)dk_0]\) is concave, (246.2) as in S-OPTION-16 §2 gives \(\kappa<k_0\), as claimed.