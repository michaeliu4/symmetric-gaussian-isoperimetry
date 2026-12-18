# S-OPTION-11. An entry through pressure .12 from the undamped fit

**Alternate route.** Use the same positive T133 maximizing contact and notation as T254 and R250-pressure, with \(0<b\le B_*=.12\), \(B=ab\), \(\epsilon=b^2D\), \(\lambda=\Lambda/\epsilon\), \(\gamma=\Gamma/\epsilon\), \(t=T/D\). From R250-pressure, without numerical V95–96 or G170, we get
\[
  D<.290,\quad t<.630,\quad\gamma<.670,\quad\lambda<.403,\quad
  c=\operatorname{tr}C_0<2.72\epsilon,\quad 1-y>.517\gamma D.
\]
This is **entry only**. We use ordinary stability on the compact essential core. S-OPTION-10's method is retained but not its numerical premises.

## 1. Two prices of a constant normal predictor

Use \(U=\Sigma^{-1/2}F\Sigma^{-1/2}\), \(G=NF^{-1}-aI\), \(C_0=N-F\Sigma^{-1}F\succeq0\), \(\mathcal R=Z-N+bNF^{-1}N\succeq0\), \({\rm tr}\mathcal R=(\gamma-\lambda)\epsilon\). Write \(w,w'\) for upper bounds in \(N\preceq wF,\ Z\preceq w'M\).
Initially \(D<1.01,\ t<1.016,\ \lambda<1.42\) by R250-pressure. Hence \(Q=1-B-\Lambda>.964,\ F\succeq b(I+2N)/(3-Q)\succ.49 b I,\ M\succ.47 b I\). By the first of T134.2 at zero,
\[
 w,w'\le w_s=B_*+\sqrt{Dt/.47}\le1.598 .
\]
Indeed use the largest generalized \(Z/M\) term in the trace, and \(Z\succeq NF^{-1}M\) as in S-OPTION-10. Since \(E\operatorname{tr} A^3=bT+a(Q-\Lambda)\le B_*(1+tD)\), Hölder on each direction gives \(\|N\|\le\|Z\|/(1-bw)\le[B_*(1+tD)]^{2/3}/(1-.12w_s)<.49\). Thus \(\|\Sigma^{-1}\|<2,\ \|\Sigma\|\le(1-b^2/4)^{-1}<1.004,\ \|U\|^2\le\|\Sigma^{-1}\|\|N\|<1\).

Take \(\zeta\) so that \(2b\operatorname{Sym}G\succeq-\zeta I\). We can use
\[
 \zeta\ge\min\{.28,.015+.64c\}.
 \tag{1}
\]
For the first estimate use \(2b^2+\|N\|/(4\cdot.49)<.28\), by the contraction anticommutator in R247-finite-entry. For the second use \(U\succeq gbI,\ g\ge.493\) as below. Just as in R249-shell-entry §2,
\(\|F\Sigma^{-1}-U\|\le\|\Sigma\|\|U\|\|\Sigma^{-1}\|c/4\le.502c\):
commute \(U\) with \(S^2=I-bU+U^2+SC_0 S\), \(S=\Sigma^{-1/2}\), subtract midranges in the commutator of the two positive matrices and invert the positive Sylvester map. Apply the anticommutator instead to \(C_0 F^{-1}\); now \(2B_*^2(1-g)+[2B_*\cdot.502+1/(4\cdot.49)]c<.015+.64c\).

In S-OPTION-10 §1 retain the *relative* loss, using \(z=\lambda/\gamma\in[0,1]\):
\[
 t\ge [1-B_*w-\zeta(1-z)]\gamma,\qquad
 1-y>\ell\gamma D,\quad
 \ell\le\frac{1-B_* w-\zeta}{(1+B_*/.586)(1+1.12w')}.
 \tag{2}
\]
Indeed the two Schur bounds, at zero and 1.12, dominate
\({\rm tr}(GMG^\top)+2G:\mathcal R\) and its quotient by \(1+1.12w'\) respectively, since \(Z-aM=GM+\mathcal R\). Then apply (134.1) with 1.12 by R250-pressure. We have \(\gamma>0\) by \(t>0\) and (250.1).

## 2. Operator feedback and signed angular price

Let \(D_0,t_0,\gamma_0,\lambda_0,\kappa_0\) be input bounds on \(D,t,\gamma,\lambda,c/\epsilon\), put \(e_0=B_*^2\kappa_0\). As in S-OPTION-10 §2 take
\(g\) with \(1-(2+B_*^2(2+D_0\lambda_0))g+3B_*^2g^2>0\);
then \(U\succeq gbI\). For \(e=c/D<g\),
\[
 \gamma\ge g-(2-g)e+\delta,\qquad
 \delta=\frac{\operatorname{tr}\Sigma(U-gb I)(U-a I)^2}{bD}
 \ge\frac{(g-e)^2D}{y-g(1+D)} .
 \tag{3}
\]
This is (3) there with \(y\le1\) in the numerator; use after obtaining a fit bound.

From row C onward, let \(d_0=\gamma_0-g+(2-g)e_0\),
\[
 \rho_1=B_*+(2 B_*D_0d_0)^{1/3},\qquad
 \rho=B_*+\left(\frac{1+\rho_1^2}{1-e_0D_0} B_*D_0d_0\right)^{1/3}.
\]
The largest-eigenvalue summand and \(\|\Sigma^{-1}\|\le(1+\|U\|^2)/(1-c)\) give first \(\|U\|\le\rho_1\), then \(\|U\|\le\rho\).
The normal predictor compression gives improved choices (round up):
\[
 w=\min\!\left\{w_s,\frac{\max\{g B_*+e_0D_0/(g B_*),\,\rho+e_0D_0/\rho\}}{1-e_0D_0}\right\},
 \qquad w'=\min\{w_s,w+B_*D_0\gamma_0/.47\}.
 \tag{4}
\]
In fact \(SC_0S\preceq c S^2\preceq c(I+U^2)/(1-c)\). Thus the generalized \(N/F\) operator \(U+U^{-1/2}SC_0SU^{-1/2}\) is bounded by \((U+cU^{-1})/(1-c)\). Use convexity at \(gb,\rho\), keeping \(c\le b^2 D_0\kappa_0\) at the left endpoint. For \(w'\) use \(Z=NF^{-1}M+\mathcal R\).

Use \(C=.125\) or \(.107\) for \(D_0\le .50\). Put
\[
 A=(1-C/2)(1-B_*w-\zeta),\qquad H=(1-C/2)(1-B_*w)-C/2.
\]
Apply \(C\sqrt{\lambda t}\le C(\lambda+t)/2\) in (250.1), then (2):
\[
 \gamma\le \frac{2z(1-z)}{(A+(H-A)z)^2}.
\]
Hence
\[
 \gamma\le (2AH)^{-1},\quad
 \lambda\le\frac{2z_*^2(1-z_*)}{(A+(H-A)z_*)^2},\quad
 z_*=\frac{4A}{3A+\sqrt{9A^2+8A(H-A)}} .
 \tag{5}
\]
These are the maxima for the displayed expression and its product with z, by differentiation. For \(t\) use the last part of (250.1) with the new \(\gamma_+\) and old \(t_0\).

## 3. Centered normal fit

Take \(m\) below \(Es\) by \(m^2\le1-B_*^2[1+D_0(2\lambda_0+t_0/.985)]\), using R250-pressure §1. With the new outputs \(t_+,\lambda_+\), set
\[
 h=\lambda_++\sqrt{\lambda_+ t_+/.985},\quad S_0=\lambda_++t_+/.985,\quad
 L=t_++ B_*^2\lambda_++B_*\sqrt{h(2.5j+h)}.
\]
As in S-OPTION-08 and R249-shell-entry (249.2), \(j=E(\theta-a)^2/\epsilon,\ Y=\operatorname{Var}(A+\theta\nu\nu^\top)/\epsilon\) satisfy
\[
 \begin{split}
 \sqrt j&\le \sqrt{(4t_+/3+B_* h)/1.85}+B_*\sqrt{S_0}/m+\sqrt{D_0}L/m^3,\\
 (1.985-B_*^2 D_0\lambda_+)Y&\le 3.574t_++B_*(1.62j+h)+B_*^2 L/m^2+1.036\lambda_+\\
 &\qquad+4B_*\sqrt{\lambda_+ j/2}+4\sqrt{(1+B_*^2j)D_0\lambda_+Y/2}.
 \end{split} \tag{6}
\]
Here \(1.62=1.5+B_*\) in the estimate of \(bE\theta^2(\theta-a)\) by (246.6) of R246-affine-center. The exact v term retained as in R249 is at most \((2-Q+\epsilon Y)\Lambda\), since \(|E(A+\theta\nu\nu^\top)|^2\ge Q-\epsilon Y\). No preliminary tiny bound on Y is needed.

By (246.2) of R246-affine-center,
\[
 c/\epsilon\le
 \frac{Y-(g-(2-g)e_0-\lambda_+)_+}
 {1-\min\{B_*w+.0144,\ 2.08 D_0 e_0\}}.
 \tag{7}
\]
Indeed \(C_0\preceq N\preceq wF\), and \(C_0\preceq I-N\) since \(\|N\|<.49\); alternatively \(b\|F^{-1}+b(I-N)^{-1}\|<2.08\). Keep \({\rm tr}\mathcal R\) via (3). In row A use only the first denominator option and omit the positive part.

Finally use \(e_+=B_*^2\kappa_+\), \(q=\gamma-g+(2-g)e_+\ge0\). Combining (2) and (3),
\[
 D\le \frac{(1-g)q}{(g-e_+)^2+(g+\ell\gamma)q}.
 \tag{8}
\]
In A use the bound
\((1-g)/[g+\ell(g-(2-g)e_+)+2(g-e_+)\sqrt\ell]\) by AM–GM. Thereafter the right side increases through \(\gamma_+\) since \((g-e_+)^2>\ell q_+^2\) at that endpoint.

## 4. Six substitutions on the same core

Each line uses the preceding estimates, not a subdivision of pressure or shape. Dashes denote unnecessary initial inputs.

\[
\begin{array}{c|ccccc|cc|cccc}
 &D_0&t_0&\gamma_0&\lambda_0&\kappa_0&m&g&w&w'&\zeta&\ell\\\hline
 A&1.01&1.016&-&1.42&-&.963&.493&1.60&1.60&.280&.156\\
 B&.630&.965&1.46&.770&10.4&.980&.495&1.26&1.26&.076&.260\\
 C&.500&.790&.960&.570&6.30&.984&.496&.862&.990&.045&.334\\
 D&.400&.688&.784&.466&4.20&.987&.496&.490&.575&.031&.458\\
 E&.330&.646&.700&.418&3.20&.988&.496&.405&.465&.025&.505\\
 F&.305&.634&.675&.405&2.85&.989&.496&.383&.437&.024&.517
\end{array}
\]
\[
\begin{array}{c|ccc|cc|cc}
 &\gamma_+&\lambda_+&t_+&j_+&Y_+&\kappa_+&D_+\\\hline
 A&1.455&.764&.964&10&8.20&10.40&.630\\
 B&.955&.566&.790&5.50&5.20&6.30&.500\\
 C&.7815&.466&.688&3.30&3.72&4.12&.400\\
 D&.700&.418&.646&2.62&3.03&3.20&.330\\
 E&.675&.405&.6335&2.16&2.76&2.85&.305\\
 F&.670&.403&.630&2&2.65&2.72&.290
\end{array}
\]
For reproducibility, (5)'s first bounds are below
\(1.45339,.94120,.78022,.69312,.67324,.66863\).
The two tests in (6) at the tabulated bounds have left minus right greater than .052 and .132 respectively, with right/left ratios decreasing in the tested variable (substitute j first). The quotients in (7) are below
\(10.333,6.233,4.108,3.191,2.828,2.689\);
the D bounds are below
\(.62916,.49642,.39815,.32365,.29705,.28992\).
These comparisons involve only rational arithmetic and square and cube roots. This gives the stated entry, not an exclusion by itself.
