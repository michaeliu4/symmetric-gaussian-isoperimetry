# S-OPTION-13. The reciprocal normal pencil and a trace-centered pressure fit through .15

**Alternate entry, not an exclusion.** For the actual T133/T240 positive contact in S-OPTION-12 and notation of T254, \(0<b\le B_*:=.15,\ \epsilon=b^2D\), one has
\[
 \boxed{\quad D<.310,\quad t<.651,\quad \gamma<.692,\quad
 \lambda<.416,\quad c=\operatorname{tr}C_0<1.96\epsilon,\quad 1-y>.525\gamma D.\quad}
\]
Use S-OPTION-12, T257 (first two C values), the algebraic T253, and the pressure-independent identities of S-OPTION-11, T246 and R246-affine-center. No G170 subdivision or V96 aperture is needed. The new points are (i) measuring the **loss** in a Schur test by the *opposite* regression, and (ii) fitting on the support-centered field before converting back to an ordinary mean. Only scalar inequalities are iterated.

## 1. A reciprocal moment controls the undamped predictor

Write \(W=F^{-1/2}NF^{-1/2},\ S=\Sigma^{-1/2},\ U=SFS,\ G=NF^{-1}-aI\). The coordinate Gram matrix and the positive-core hypothesis give \(F,N,\Sigma\succ0,\ C_0=N-F\Sigma^{-1}F\succeq0\). Let \(U\succeq gbI\) as in §3. Then \(W\succeq gbI\), since \(F^{1/2}\Sigma^{-1}F^{1/2}\) shares U's eigenvalues. For any ceiling \(W\preceq wI\),
\[
 \gamma bD={\rm tr}F(W-a)^2,\qquad
 \mathcal N:=E|G\nu|^2={\rm tr}F W(W-a)^2,
 \qquad
 {\rm tr}F (W-a)^2 W^{-1}=D-e',
\]
where \(e'=a^2{\rm tr}(\Sigma-FN^{-1}F)\). The last identity uses \({\rm tr}N=1,\ {\rm tr}F=1/a,\ a^2{\rm tr}\Sigma=1+D\). If \(c<1\),
\[
 e'\le a^2 {\rm tr}(\Sigma F^{-1}C_0 F^{-1}\Sigma)
   \le \frac{c}{g^2(1-c)} .
 \tag{1}
\]
Indeed the first bound linearizes the positive inverse at \(F\Sigma^{-1}F\). For the second put \(J_0=SC_0 S,\ H_0=I-bU+U^2\). Then \(S^2=H_0+J_0,\ J_0\preceq cS^2\), so \(\Sigma\preceq H_0^{-1}\preceq\Sigma/(1-c)\). Thus \({\rm tr}\Sigma U^{-1}J_0U^{-1}\le (gb)^{-2}{\rm tr}H_0^{-1}J_0\), by commutation with \(H_0\), proving (1).

With current bounds \(D_0,t_0,\gamma_0,\kappa_0\) for \(D,t,\gamma,c/\epsilon\), take \(e=B_*^2\kappa_0,\ c_*=D_0 e\). If \(c_*<1,\ e<g^2(1-c_*)\), the chord \(W\preceq w+gb-wgbW^{-1}\) implies
\[
 \frac{\mathcal N}{b\gamma D}\le \frac{u}{B_*},\qquad
 u\ \ge\ B_* \min\left\{w,\ w+gB_*-
                 \frac{wg}{\gamma_0}\left(1-\frac e{g^2(1-c_*)}\right)\right\}.
 \tag{2}
\]
Use only \(u=B_*w\) initially. T257 and \(t>0\) give \(\gamma>0\).

Take \(2b\operatorname{Sym}G\succeq-\zeta I\) as in §3. The constant matrix test G in T134.2 and \(Z-aM=GM+\mathcal R\), \({\rm tr}\mathcal R=(\gamma-\lambda)\epsilon\), give
\[
 t\ge[1-u-\zeta(1-z)]\gamma,\qquad z=\lambda/\gamma .
 \tag{3}
\]
Here \({\rm tr}GMG^\top=\gamma bD-b\mathcal N\). If \(Z\preceq w_s M\), S-OPTION-11 (2) with the improved loss gives \(1-y>\ell\gamma D\) for
\[
 \ell\le \ell_1=\frac{1-u-\zeta}{(1+B_*/.586)(1+1.13w_s)}.
\]
We may instead take \(\ell\le\ell_2\), where
\[
 \ell_2=\frac{(1-u-\zeta/2)^2}{(1+B_*/.586)
  [1-u+1.13(u/B_*+B_*\gamma_0D_0/.489)]}.
 \tag{4}
\]
Indeed test the damped Schur bound by scalar multiples of G: its linear moment \(G:(Z-aM)\) divided by \(\gamma bD\) is at least \(1-u-\zeta/2\). In the quadratic moment, \(Z=N-bNF^{-1}N+\mathcal R\preceq N+\mathcal R\), \(\|G\|^2\le\gamma_0 D_0/.489\) by \(F\succeq .489bI\), and
\[
 \frac{{\rm tr}G(M+1.13 Z)G^\top}{\gamma bD}
 \le 1-\frac{\mathcal N}{\gamma D}
 +1.13\left(\frac{\mathcal N}{b\gamma D}+\frac{b\gamma_0D_0}{.489}\right).
\]
To see the claimed denominator with \(1-u\), use (2) on the combined coefficient \(1.13-b\), then increase b to \(B_*\) **only if** \(\gamma_0D_0/.489\ge u/(1.13B_*)\). This condition holds on every row using (4), as specified below. Optimize the scalar multiple and apply the exterior price of S-OPTION-12 §1. There is no second stability debit.

## 2. Measure the derivative fit before undoing the pressure centering

Write \(\Psi=A+\theta\nu\nu^\top,\ C_0'=E\Psi,\ V=\Psi-pC_0',\ Y=\operatorname{Var}(\Psi)/\epsilon,\ J=2.066t,\ h=\lambda+\sqrt{.295\lambda/.977}\).
By S-OPTION-12, \(\mathcal J(\theta)\le J\epsilon,\ {\rm Cov}(q,s)\le h\epsilon\). The sign-sensitive identity from T246's even form is
\[
 \mathcal J(P,\theta)=E q\theta-(1-B)E\theta,\qquad
 (1-B)(E\theta-a)=bT-2a\Lambda-\mathcal J(P,\theta).
\]
Since \(0\le bT-2a\Lambda\le bT\) by \(\lambda\le1.29t\), and \(\mathcal J(P)=\Lambda\), it follows that
\[
 |E\theta-a|\le bD H,\qquad
 H=(t+B_*\sqrt{\lambda J})/.977,\qquad
 E(\theta-a)^2/\epsilon\le j:=
 [\sqrt{J/2}+B_*(1+DH)\sqrt{\lambda/2}]^2+DH^2.
 \tag{5}
\]
Indeed \(\mathcal J(\theta)\ge2E(\theta-pE\theta)^2\) and \(v=EP^2\le\Lambda/2\).

Apply the same form to \(\Psi\) (componentwise) **before** linearizing the ordinary mean. By R246 (246.4)'s ground derivation with T253,
\[
 2E|V|^2/\epsilon\le\mathcal J(\Psi)/\epsilon
 \le 2.611t+B_*(1.65j+h)+B_*^2 H+B_*^2Y=:2Y_p .
\]
For clarity, the unscaled upper bound is \(1.611EK_{\rm ang}+b^2T-B\Lambda+bE\theta^2(\theta-a)+B\epsilon Y\). The angular tail uses \(\theta\le s\) and R246 §2:
\(E\theta^2(\theta-a)\le(1.5+a)\epsilon j+\epsilon h+a^2|E\theta-a|\).

Put \(d_0=D/(1+D)\). Since \(|C_0'|^2=Q+E\theta^2-\epsilon Y,\ {\rm tr}C_0'=1/a-b+E\theta,\ a^2(d+1)=1+D-B+a^2\), expanding around \(aI/(1+D)\) yields
\[
 |C_0'|^2\le Z_0=1+B_*^2D(2H+j),\qquad
 |C_0'-aI/(1+D)|^2\le Z_1=d_0+B_*^2D(2d_0H+j).
\]
Here the pressure-independent remainder in the second expansion is \(d_0+(a^2-B)d_0^2\). Most importantly \({\rm tr}V=\theta-pE\theta+bP\). Hence
\[
 Y=\frac{E|V+PC_0'|^2}{\epsilon}
 \le Y_p+\frac{\lambda Z_0}2+2\sqrt{\lambda Y_p Z_1/2}
           + B_*[\sqrt{\lambda J}+B_*\lambda] .
 \tag{6}
\]
Use the centered matrix in the Cauchy term; for the scalar trace use \(E P(\theta-pE\theta)\le\epsilon\sqrt{\lambda J}/2\). All terms on the right increase in the upper bounds for \(D,t,\lambda\), and its ratio to Y decreases strictly. This uses no derivative of the centered mean.

## 3. Explicit substitutions and output

Only the numerical constants change in the feedback of S-OPTION-11 §§1–4. For clarity:
* Always \(\|N\|<.452,\ \|\Sigma^{-1}\|<1.83,\ \|\Sigma\|<1.006,\ \|U\|\le\sqrt{1.83\cdot.452}<.91\). Also \(F\succeq .489 bI\) by R27 and S-OPTION-12. Thus \(\zeta\) may be taken as any upper bound on \(\min\{.277,.023+.64c_*\}\) using the contraction anticommutator and the commutator bound there. Indeed \(2B_*^2+.452/(4\cdot.489)<.277\) and \(B_*1.006(1.83)(.91)/2+1/(4\cdot.489)<.64\).
* The U floor test is \(1-[2+B_*^2(2+L)]g+3B_*^2 g^2>0\), where \(L=\lambda D\le.823,.50,.30\) in A,B,C–E respectively. Use \(g=.492,.494,.495\). For \(w_s\) take \(B_*+\sqrt{\min(.785,t_0 D_0)/.480}\). In A use \(w\ge w_s\). Subsequently with \(d_1=\gamma_0-g+(2-g)e\), as in S-OPTION-11 (3)–(4), take
\[
 \rho_1=B_*+(1.83 B_*D_0d_1)^{1/3},\quad
 \rho=B_*+\left[\frac{1+\rho_1^2}{1-c_*}B_*D_0d_1\right]^{1/3},\qquad
 w\ge\frac{\max\{g B_*+c_* /(g B_*),\rho+c_* /\rho\}}{1-c_*}.
\]
* For \(C=.127\) in A,B and .125 thereafter, put \(A_1=(1-C/2)(1-u-\zeta),\ H_1=(1-C/2)(1-u)-C/2,\ z_*=4A_1/(3A_1+\sqrt{9A_1^2+8A_1(H_1-A_1)})\). T257, (3), and S-OPTION-11 (5) give upper bounds
\[
 \gamma\le(2A_1H_1)^{-1},\qquad
 \lambda\le\frac{2z_*^2(1-z_*)}{[A_1+(H_1-A_1)z_*]^2},\quad
 t\le\sqrt{\gamma/2}\,(1+C\sqrt{t_0}+C^2 t_0/8).
\]
* In (6) use the new displayed \(t_+,\lambda_+\), old \(D_0\), and test at \(Y=Y_+\). R246 (246.2), as in S-OPTION-11 (7) with its optional positive numerator debit simply omitted, implies
\[
 c/\epsilon\le Y_+/[1-\min\{B_*w+B_*^2,\ 2.09c_*\}]
\]
since \(b\|F^{-1}+b(I-N)^{-1}\|\le 2.0411+.0225/.548<2.09\). Only the first denominator estimate is used initially.
* Finally with \(e_+=B_*^2\kappa_+,\ q_*=\gamma_+-g+(2-g)e_+\), use S-OPTION-11 (8) to get
\[
 D\le\frac{(1-g)q_*}{(g-e_+)^2+(g+\ell\gamma_+)q_*}
\]
in B–E as \((g-e_+)^2-\ell q_*^2>.105\), and in A use its AM–GM version
\((1-g)/[g+\ell(g-(2-g)e_+)+2(g-e_+)\sqrt\ell]\).

The successive substitutions are on the same core; each line enters with the preceding upper bounds. Initially \(D_0=1,t_0=1.18\). Use \(\ell_1\) for A,B and \(\ell_2\) thereafter.
\[
\begin{array}{c|cccc|cccccc}
 &w&u&\zeta&\ell&\gamma_+&\lambda_+&t_+&Y_+&\kappa_+&D_+\\\hline
 A&1.43&.2145&.277&.154&1.563&.819&1.010&3.920&5.140&.610\\
 B&1.11&.153&.069&.252&.942&.559&.777&2.560&3.010&.480\\
 C&.614&.070&.044&.405&.744&.446&.680&2.085&2.245&.362\\
 D&.488&.047&.035&.496&.700&.420&.654&1.920&2.000&.320\\
 E&.453&.041&.0325&.525&.692&.416&.651&1.885&1.960&.310
\end{array}
\]
For verification, the bounds for w are below \(1.42884,1.10404,.60929,.48122,.44340\); those for \(\ell\) are above \(.15484,.25286,.40669,.49756,.52592\). The condition after (4) in C–E has margins \(>.20\). The right sides of (6) are below \(3.87320,2.54856,2.07615,1.90975,1.86932\). The final D expressions are below \(.60745,.47657,.35964,.31868,.30977\). No conclusion about equality cases or pressures outside this test is implied.
