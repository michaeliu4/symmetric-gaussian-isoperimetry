# S-OPTION-16. Cancel the trace by the unbalanced shell before the first fit, through .18

**Alternate entry only.** Use S-OPTION-15 and T259 for a smooth compact T133/T240 positive contact, \(0<b\le B_*:=.18,\ \epsilon=b^2D\), with notation of S-OPTION-13. No conjecture, terminal contradiction, or prescribed-dimension equality is inferred. We obtain
\[
 D<.366,\quad t<.685,\quad\gamma<.743,\quad\lambda<.453,
 \qquad Y<2.10,\quad c/\epsilon<1.71,\quad 1-y>.46\gamma D .
\]
The gains are uniform: use the translated cubic on **all** spectral directions, charge the trace against the *complementary* shell \(\gamma-\lambda\) before estimating even the first normal defect, and retain the common radial factor \(D/(1+D)\) until the mixed Cauchy payment. There are five successive scalar substitutions on one core, no grid of pressure/curvature cases. Only the identities or pressure-independent arguments in S-OPTION-11/13, R246, R253–255, T225, T246 and T253 are used in addition to the .18 inputs.

## 1. The translated reciprocal pencil

Write \(F=M+bN,\ C_0=N-F\Sigma^{-1}F,\ c=\mathrm{tr}C_0,\ U=\Sigma^{-1/2}F\Sigma^{-1/2},\ W=F^{-1/2}NF^{-1/2},\ G=NF^{-1}-aI\). Use current upper bounds \(D_0,t_0,\gamma_0,\lambda_0,\kappa_0\) on \(D,t,\gamma,\lambda,c/\epsilon\) and current lower price \(1-y>\ell_0\gamma D\). Initially only \(D_0=1,t_0=1.48\) are needed. Use g satisfying the S-OPTION-11 floor test
\[
 1-(2+B_*^2(2+L))g+3B_*^2g^2>0,\qquad L\le\min(.816,\lambda_0D_0),
\]
so \(U,W\succeq gbI\). Put \(e=B_*^2\kappa_0,\ c_*=D_0 e,\ r_0=\gamma_0-g+(2-g)e\) after the first step. For \(I(f)=\operatorname{tr}\Sigma f(U)\), S-OPTION-11 (3) gives
\[
 \delta=I((x-gb)(x-a)^2)/(bD)\le\gamma-g+(2-g)e,\quad
 \delta\ge (g-e)^2 D/[y-g(1+D)].
\]
Choose \(\omega>0,\ \rho>B_*(1+\omega)\) with
\[
 2\omega(g-e)+(g+\ell_0\gamma_0)\omega^2\ge r_0,\quad \ell_0\omega^2<1,
 \quad (\rho-gB_*)(\rho-B_*(1+\omega))^2>
       (1+\rho^2)B_*(1-g)\omega^2/(1-c_*).
\]
Then \(I((x-gb)(x-a-\omega a)^2)\le b(1-g)\omega^2\) by R254 §1, i.e. expand and use \(yc\le eD,\ y\le1-\ell_0\gamma D\). Hence \(\|U\|\le\rho\): use the top summand, \(\|\Sigma^{-1}\|\le(1+\|U\|^2)/(1-c_*)\), and monotonicity after dividing the cubic by \(1+x^2\).

Bound \(W\preceq wI\) by \(w=1.412\) initially, then as in S-OPTION-11 (4) take
\[
 w\ge\max(gB_*+c_* /(gB_*),\rho+c_* /\rho)/(1-c_*).
\]
Here the left spectral endpoint uses the actual \(c\le b^2D_0\kappa_0\). Take \(\beta_0=1.009/.488\) and \(r_*=\max(3,\sqrt{\beta_0w/B_*})\). By R255 with \(f=.488b,\ K=1.009\), a sufficient bound \(2b\operatorname{Sym}G\succeq-\zeta I\) is
\[
 \zeta\ge\max\{.01435\beta_0 w^2,\ B_*^2[2-2/\beta_0+(1+r_*)(r_*-3)^2/(4\beta_0)]\}.
\]
Indeed for \(1/r\le1/4\) use R255 directly; on \([1/4,1/3]\) the quartic in \(1/r=\sqrt{b/(\beta_0w)}\) is convex (second derivative positive at \(1/4\) and increasing), so compare to \(1/4\) and the upper endpoint. For \(1/r\ge1/3\) the loss is at most \(2B_*^2(1-1/\beta_0)\).

Take u with \(E|G\nu|^2/(\gamma D)\le bu/B_*\) by S-OPTION-13 (2):
\[
 u\ge B_*w\quad\text{initially},\qquad
 u\ge B_*\min\{w,w+gB_*-(wg/\gamma_0)(1-e/[g^2(1-c_*)])\}\quad\text{later}.
\]
Put \(z=\lambda/\gamma,\ R=1-u-\zeta,\ \xi=.74\). The constant normal predictor gives \(t\ge (R+\zeta z)\gamma\). Use T259 with \(C=.148\) (.146 if \(D_0\le .50\)), charging \(C\sqrt{\lambda t}\le C(\xi t+\lambda/\xi)/2\). Thus for
\[
 A=(1-C\xi/2)R,\quad H_1=(1-C\xi/2)(1-u)-C/(2\xi),\qquad
 z_*=\frac{4A}{3A+\sqrt{9A^2+8A(H_1-A)}},
\]
S-OPTION-11 (5) gives
\[
 \gamma\le (2AH_1)^{-1},\qquad
 \lambda\le 2z_*^2(1-z_*)/[A+(H_1-A)z_*]^2 .
\]
Take upper bounds \(\gamma_+,\lambda_+\) accordingly, and \(t_+\) so
\(t_+>\sqrt{\gamma_+/2}(1+C\sqrt{t_+}+C^2t_+/8)\); the right/left ratio decreases.

For \(w_s=\min(1.412,B_*+\sqrt{t_0D_0/.484})\) we have \(Z\preceq w_s M\) by S-OPTION-15. Put
\[
 P_1=R/(1+1.14w_s),\qquad
 P_2=\frac{(1-u-\zeta/2)^2}
 {1+1.14u/B_*+\max(0,1.14 B_*\gamma_0D_0/.488-u)} .
\]
T134.2 gives \(W_{\rm ext}(1.14)/b\ge P_i\gamma D\) for either. This is S-OPTION-13 §1 with constants changed; for \(P_2\) bound \((1.14-b)u/B_*+b\gamma_0D_0(1.14)/.488\) by the larger b endpoint. Take \(P_1\) in A,B below, \(P_2\) in C–E. For \(z_0=0\) except \(z_0=.10\) in E we have \(z\ge z_0\): in E use \(2z\ge\gamma\min(A,H_1)^2\ge(g-(2-g)e)\min(A,H_1)^2>.25\). Thus by retaining the other term \(\Lambda\) in (134.1), \(1-y>\ell\gamma D\) provided
\[
 \ell\le(P_i+.18 z_0/.586)/(1+.18/.586),
\]
using \(P_i\ge z_0\).

## 2. The trace shares the unbalanced payment

Use \(V=\Psi-pE\Psi,\ \Psi=A_{\rm shape}+\theta\nu\nu^\top,\ Y=\operatorname{Var}\Psi/\epsilon,\ Y_p=E|V|^2/\epsilon,\ P=p-1,\ v_0=EP^2/\epsilon,\ w_0=t-k_0\). Put
\[
 J=2.18t_+,\quad q_*=\sqrt{\lambda_+J},\quad
 H=(t_++B_*q_*)/.967,\qquad
 j=(\sqrt{J/2}+B_*(1+D_0H)\sqrt{\lambda_+/2})^2+D_0H^2 .
\]
These bound the quantities in S-OPTION-13 (5). As there and in R253 §2,
\[
 Y_p\le1.3055t+.09(1.68j+\lambda_+)+.0162(H+Y)
           +.09\sqrt{\lambda_+ w_0/.967}-.8055w_0.
\]
To undo this fit write \(d=D/(1+D),\ d_*=D_0/(1+D_0)\),
\(Z_0=1+.0324D_0(2H+j),\ Z_1=d_*+.0324D_0(2d_*H+j)\).
Then \(|E\Psi|^2\le Z_0,\ |E\Psi-aI/(1+D)|^2\le (d/d_*)Z_1\). Thus
\[
 Y\le Y_p+v_0 Z_0+2\sqrt{v_0Y_p Z_1d/d_*}
       +2a(1-d)[E P(\theta-pE\theta)/\epsilon + b v_0].               \tag{1}
\]

Use ordinary Cauchy \(E P(\theta-pE\theta)/\epsilon\le q_*/2\) or take fraction \(.97m^2(1+D)/(2y)\le1\) of this comparison by the **signed** estimate (R253 (253.3), T259 (259.1)):
\[
 \frac{bm^2E P(\theta-pE\theta)}{\epsilon}
 \le X-t+.040v_0+.126\sqrt{(\lambda-2v_0)w_0}
                 +.18(.338)\sqrt{v_0 w_0/1.934}.
\]
Here \(X=y(\Xi+\Lambda-EP^2)/D\); the fraction is admissible by \(1+D\le y(2+.0324\cdot.816)\).
Since \(\lambda\le .777\), absorb the term with .126 after multiplication by .97 by \((\lambda-2v_0)/2+.0075w_0\), and all remaining multiples of \(\sqrt{w_0}\) by \(.798w_0+.004\), using \(.09\sqrt{.777/.967}+.97(.18)(.338)\sqrt{.777/(2\cdot1.934)}<.108\).
Most importantly, by T225
\[
 .97X-\gamma+\lambda\le .97^2(1+.0324/8)/4 .
\]
This keeps the signed payment useful even **before** a lower bound on y beyond \(1/2\) has been fitted.

Explicitly, with a trial upper \(Y_+\) take
\[
 \begin{split}
 A_p&=1.3055t_++ .09(1.68j+\lambda_+)+.0162(H+Y_+)+.004,\\
 U_Y&= A_p+\lambda_+Z_0/2+\sqrt{2\lambda_+A_p Z_1}
       +.18(q_*+.18\lambda_+)/(1+D_0),\\
 U_E&=U_Y-.97t_+-.09(.97)(.959)^2 q_*+.97(.020)\lambda_+
                          +.97^2(1+.0324/8)/4.
 \end{split}
\]
The ordinary bound in (1) gives \(Y<Y_+\) when \(U_Y<Y_+\), since the ratio decreases. The signed bound then gives \(Y-\gamma+\lambda\le U_E\). In both estimates the increasing endpoint \(d=d_*\) is valid: the mixed term before taking this endpoint is \(\sqrt{2\lambda_+A_pZ_1d/d_*}\), its derivative at \(d_*\) exceeds \(.18(q_*+.18\lambda_+)\) by substitution. In the signed case bound the remaining multiplier of \(b q_*\) by \(1-d-.97(.959)^2/2\), nonnegative as an upper bound for \(d\le1/2\).

By R246 (246.2) take
\[
 \kappa_+> U_E/[1-\min\{.18w+1.20(.0324),\,2.13c_*\}].
\]
Use only the first estimate in A. Indeed \(C_0\preceq N\preceq.543 I,\ C_0\preceq wF\), \(.543/.457<1.20,\ 1/.488+.0324/.457<2.13\).
Finally put \(e_+=.0324\kappa_+,\ q=\gamma_+-g+(2-g)e_+\). S-OPTION-11 (8) gives
\[
 D\le (1-g)q/[(g-e_+)^2+(g+\ell\gamma_+)q]
\]
in B–E, since \((g-e_+)^2>\ell q^2\); in A use \((1-g)/[g+\ell(g-(2-g)e_+)+2(g-e_+)\sqrt\ell]\).

## 3. Substitutions on the same core

Each row takes the previous row's outputs as upper bounds, and the previous \(\ell\) as \(\ell_0\). Initially \(L<.816\).
\[
\begin{array}{c|ccccccc}
 &g&\omega&\rho&w&\zeta&u&\ell\\\hline
 A&.489&-&-&1.412&.060&.25416&.200\\
 B&.492&.78&.71&1.12&.040&.190&.240\\
 C&.493&.56&.57&.69&.034&.105&.328\\
 D&.494&.38&.46&.545&.034&.073&.410\\
 E&.494&.318&.423&.49&.034&.062&.460
\end{array}
\qquad
\begin{array}{c|cccccc}
 &\gamma_+& t_+&\lambda_+&Y_+&\kappa_+&D_+\\\hline
 A&1.280&.917&.777&3.75&4.25&.60\\
 B&1.040&.821&.635&2.875&2.73&.53\\
 C&.825&.725&.504&2.37&2.05&.43\\
 D&.763&.695&.465&2.18&1.80&.38\\
 E&.743&.685&.453&2.10&1.71&.366
\end{array}
\]
For direct verification the g tests exceed .00021. The four required \(\omega\) roots are below .77352, .55654, .37698, .31667. The upper prices available for \(\ell\) exceed .20109, .24334, .32913, .41176, .47023. In the output calculation \(U_Y<3.70534,2.85441,2.35805,2.16274,2.08847\) respectively, the \(\kappa\) quotients are below \(4.19690,2.69525,2.031994,1.77434,1.68237\), and the D bounds are below \(.59461,.51806,.42795,.37796,.35775\). Each comparison here uses only rational operations and positive square roots.