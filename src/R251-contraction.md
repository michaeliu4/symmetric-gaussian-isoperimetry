# R251-contraction. Pair the two noncommuting pieces at pressure .12

In the ordinary T133 setting of R250-pressure, \(0<b\le b_*:=.12\), T254 notation, the following hold:
\[
 \boxed{D<.119,\quad t<.560,\quad \gamma<.536,\quad
   \lambda<.269,\quad c<1.28\epsilon,\qquad 1-y>.517\gamma D.}          \tag{251.1}
\]
This extends the proof method of R249-shell-entry. Use S-OPTION-11, T253 as the joint Gauss estimate, and only the identities in R246-affine-center, G297 and T246, not any smaller-pressure conclusion. All norms except when marked HS are operator norms. Throughout \(F=M+bN,\ C_0=N-F\Sigma^{-1}F,\ c=\operatorname{tr}C_0,\ U=\Sigma^{-1/2}F\Sigma^{-1/2}\), and \(I(f)=\operatorname{tr}[\Sigma f(U)]\).

## 1. Fit and starting bounds

Use S-OPTION-11 to enter row A below with \(\kappa_-=2.72\) and the last relation in (251.1). Thus \(Q>.983,\ F\succeq .495 b I\) by R27, \(m>.985\) by R250 (\(m^2\ge1-b_*^2[1+D(2\lambda+t/.985)]\)). Take \(g=.497\), so \(U\succeq gbI\) by the test in S-OPTION-11 §2. Each line uses incoming upper bounds \(D_0,t_0,\gamma_0,\lambda_0,\kappa_-\) for \(D,t,\gamma,\lambda,c/\epsilon\), with \(\kappa_-\) the preceding row's \(\kappa\).
\[
\begin{array}{c|cccc|ccc}
 &D_0&t_0&\gamma_0&\lambda_0&j<&Y<&\kappa\\\hline
 A&.290&.630&.670&.403&1.85&2.160&2.20\\
 B&.240&.605&.615&.310&1.56&1.815&1.72\\
 C&.180&.580&.572&.287&1.33&1.620&1.47\\
 D'&.145&.568&.550&.275&1.21&1.514&1.34\\
 E&.128&.563&.540&.271&1.15&1.465&1.28
\end{array}
\]
Here \(j=E(\theta-a)^2/\epsilon,\ Y=\operatorname{Var}(A+\theta\nu\nu^\top)/\epsilon\). Put
\[
 h=\lambda_0+\sqrt{\lambda_0 t_0/.985},\quad S_0=\lambda_0+t_0/.985,
 \quad L=t_0+.0144\lambda_0+.12\sqrt{h(2.5j+h)} .
\]
Use (249.2), now with T253 instead of the separate .62 and angular slope:
\[
\begin{split}
 \sqrt j&\le \sqrt{(4t_0/3+.12h)/1.85}+.12\sqrt{S_0}/.985+\sqrt{D_0}L/.985^3,\\
 1.985Y&\le 2.611t_0+.12(1.62j+h)+.0144L/.985^2+1.04\lambda_0\\
 &\qquad+.48\sqrt{\lambda_0j/2}+4\sqrt{(1+.0144j)D_0\lambda_0Y/2}.
\end{split}                                                        \tag{251.2}
\]
For the 1.04 use \( |E(A+\theta\nu\nu^\top)|_{\rm HS}^2\ge Q-\epsilon Y>.96\) from row A even with \(2\lambda_0\) in place of \(1.04\lambda_0\), which gives \(Y<3\). The two tests with 1.04 have left minus right \(>.008\) at all entries and decreasing right-to-left ratios. Equation (246.2) and S-OPTION-11 (3) yield, with \(e_-=b_*^2\kappa_-\),
\[
 c/\epsilon\le \frac{Y-g+1.503 e_-+\lambda_0}{1-2.04 e_-D_0}
 <2.176,1.703,1.461,1.333,1.275
\]
respectively, proving the \(\kappa\) column. Indeed \(b\|F^{-1}+b(I-N)^{-1}\|<2.04\): use \(3-Q<2.017\) in R27 and \(I-N=\Sigma-bF\succeq (1-.12\|U\|)\Sigma\) with the following initial bounds, which precede row A's fit.

With either the old or updated bounds \(e=b_*^2\kappa,\ c/D\le e\), put
\[
 d_0=\gamma_0-g+1.503e,\quad
 \delta=I((u-gb)(u-a)^2)/(bD)\le d_0,\qquad
 y\ge Y_*(D)=g(1+D)+(g-e)^2D/d_0.
\]
This is S-OPTION-11 (3). As there, \(K_0=\|\Sigma^{-1}\|<2,\ \rho=\|U\|\le b_*+(K_0 b_* D d_0)^{1/3},\ K_0\le(1+\rho^2)/(1-c)\). Starting with row A and \(\kappa=2.72\) gives successively \(\rho<.374,\ K_0<1.16,\ \rho<.332,\ K_0<K:=1.15\). Also \(\|\Sigma\|<1.004\). The final column and the next estimates always use the **new** \(\kappa\).

## 2. Avoid the triangle loss in \(G=NF^{-1}-aI\)

Use the following bounds:
\[
\begin{split}
 P_0&=(K b_*D_0 d_0)^{1/3},\quad \rho_0=b_*+P_0,\quad
 B_0=1.075\max((1-g)b_*,P_0),\\
 H_0&=(1-g)b_*+.11 eD_0+eD_0/(8\cdot.495 b_*),\\
 L_1&=KeD_0/(2gb_*),\qquad L_2=KeD_0/[2(P_0+b_*/2)],\quad \alpha=.18,\\
 G_0^2&=1.075^2(1+\alpha)\max\{[(1-g)b_*]^2+(1+1/\alpha)L_1^2,
                 (P_0+L_2)^2+L_2^2/\alpha\}.
\end{split}                                                           \tag{251.3}
\]
As in R249, \(B_m=F\Sigma^{-1}-aI\) has norm at most \(B_0\), and \(\operatorname{Sym}G\succeq-H_0I\); indeed \(1.075^2>1.004 K,\ 1.004 K(.332)/4<.11\).

For the key sharper estimate write \(J_0=\Sigma^{-1/2}C_0\Sigma^{-1/2}\) and \(l=Kc/2\). The conjugate of G is \(U-aI+J_0 U^{-1}\). Since \(\|J_0-lI\|\le l\), splitting about \(lI\) and using weighted Cauchy gives
\[
 \frac{\|G\|^2}{1.075^2(1+\alpha)}
 \le\max_{gb\le u\le a+P_0}\left[(u-a+l/u)^2+\frac{l^2}{\alpha u^2}\right].
\]
The displayed function is convex: its second derivative is
\(2-4al/u^3+6(1+1/\alpha)l^2/u^4>0\) by \(a/u\le1/g\). At the lower endpoint \(l/u\le L_1\) since \(c\le b^2\kappa D\); the two terms in \(gb-a+l/(gb)\) have opposite signs. At the upper endpoint \(l/u\le L_2\) by \(a\ge b/2\) and monotonicity of \(b^2/(P_0+b/2)\). Thus \(\|G\|\le G_0\). We also have
\[
                       \|G\|^2/y\le G_0^2/Y_*(D_0).
\]
Indeed use (251.3) with D in place of \(D_0\) and divide by \(Y_*(D)\). For the upper endpoint the logarithmic D derivative of the numerator is at least \(2/3\) (derivatives in \(\log D\)), whereas that of the denominator is smaller since \(Y_*(D_0)<1<3g\). For the lower endpoint the ratio of a convex quadratic to a positive affine function takes its maximum at an endpoint; at zero the quotient including the outside factors is \(<.011\), less than \(G_0^2/Y_*(D_0)\) in every row.

## 3. Charge the mixed trace to the unused part of \(\delta\)

Let
\[
 i=g^2b_*^2+(\rho_0+gb_*)b_*d_0,\qquad
 \mathcal N=i+eG_0^2,\quad
 V_0=e+b_*^2(g+d_0)+i+e(B_0^2+2b_*B_0).
\]
Then \(V_0\) bounds \(\operatorname{Var}(A-a\Pi)/D\) by R249. To verify \(E|G\nu|^2/D\le\mathcal N\), use G297's expansion with \(I_2=I(u^2(u-a)^2)\):
\[
 E|G\nu|^2=I_2+2\operatorname{tr}B_m F\Sigma^{-1}C_0+
 \operatorname{tr} C_0\Sigma^{-1}C_0+\operatorname{tr}GC_0G^\top .
\]
As in G297, \(d_0-\delta\) bounds
\[
 \frac{2\operatorname{tr}[(U-gbI)\Sigma J_0]+\operatorname{tr}C_0F^{-1}C_0}{bD}.
\]
The mixed trace in the expansion is at most \(\rho\operatorname{tr}[(U-gbI)\Sigma J_0]\), since \(u(u-a)\le\rho(u-gb)\) and the diagonal weights of \(\Sigma J_0\) in the U basis are nonnegative. Also \(\Sigma^{-1}\preceq\rho F^{-1}\). Now \(I_2/D\le g^2b^2+(\rho+gb)b\delta\); the slack to i suffices for **both** traces together, proving the estimate.

## 4. Five contractions

Write \(X=y(\Xi+\Lambda-v)/D\). Use G297 (297.2) with the preceding bounds:
\[
\begin{split}
 X&\ge\gamma-E_0,\\
 E_0&=\mathcal N+2b_*H_0\gamma_0+
 \max_{\ell\in\{\lambda_-,\lambda_0\}}\ell
  \big[G_0^2/(2Y_*(D_0))-2b_*H_0-b_*^2/4\big]\\
 &\qquad+G_0\sqrt{\lambda_0/2}\left[\sqrt{\gamma_0D_0 V_0/.495}+b_*\sqrt{\mathcal N}\right].
\end{split}
\]
Here \(\lambda_-=0\) for A,B and \(.11\) thereafter. This is R249 §3 with \(y(\Lambda-v)/D\ge b^2\lambda/4\) retained. To replace b by \(b_*\) in the paired charge, use \(H(b)=(1-g)b+.11\kappa b^2D_0+\kappa bD_0/(8\cdot.495)\) in place of \(H_0\) first: \(2bH(b)(\gamma_0-\lambda)-b^2\lambda/4\) increases since \(2(1-g)(\gamma_0-\lambda_0)>\lambda_0/4\).

By T246.1, \(\gamma\le.5+2E_0\). The first term of T223.1 gives
\(X^2\le(1+b^2/8)(\gamma-\lambda)\), since
\(-v+b\sqrt{Dv/2}\le b^2D/8\). Thus \(\lambda\le1.0018/4+E_0\). After row B, \(X\ge\gamma-.035\) and \(\gamma>.45\) by the updated c estimate. Hence \(\lambda>.11\), since T223.2 gives \(X^2\le2\lambda(1-\lambda/\gamma)\) and \((\gamma-.035)^2>.22(1-.11/\gamma)\) at .45 and thereafter by differentiation.

Use R249's final D contraction with .517 and g as here; for t use R250. Explicitly \(q_*=\gamma_+-g+1.503 e\) and
\[
 D\le \frac{.503q_*}{(g-e)^2+(g+.517\gamma_+)q_*},\qquad
 t\le\sqrt{\gamma_+/2}\,(1+.107\sqrt{t_0}+.107^2 t_0/8).
\]
The D bound increases up to \(\gamma_+\), since \((g-e)^2>.517 q_*^2\). Here are the substitutions, with no rounding inside formulas except using the indicated \(\gamma_+\) for the last two columns.
\[
\begin{array}{c|cccc|cc|ccc}
 &G_0<&Y_*(D_0)>&\mathcal N<&V_0<& E_0<&\gamma_+&\lambda<&t<&D<\\\hline
 A&.27406&.9257&.01617&.05906&.05684&.6137&.308&.602&.236\\
 B&.22242&.9610&.01135&.04624&.03499&.5700&.286&.579&.179\\
 C&.17719&.9680&.00830&.03873&.02408&.5482&.275&.567&.144\\
 D'&.15037&.9725&.00693&.03502&.01958&.5392&.271&.562&.127\\
 E&.13703&.9752&.00635&.03337&.01770&.5354&.269&.560&.119
\end{array}
\]
Every row implies the next input bounds and the last gives (251.1). No partition of the unknown pressure, curvature or size parameters is involved.