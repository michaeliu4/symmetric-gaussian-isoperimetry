# T146. Two-sided nodal reset and directional price at .10

**Scope.** Work under T133 and V107, with a positive maximizing hazard knot of adjacent ranks k and \(k+1\), a smooth compact convex centrally symmetric ordinarily stable essential factor, \(.065<b\le.10\), \(H=u-b\). This is an integrated estimate, not an assertion that the other components of the comparison leave all these prices available.

Use T141 notation, in particular
\[
 A=d\nu,\quad s=|A|,\ \alpha=A/s,\ q=s^2,\ x=\operatorname{tr}\alpha^3,\quad
 V=\operatorname{tr}\alpha^4-x^2,\ G=q^2 V,\ K=|\nabla A|^2-|\nabla s|^2.
\]
Write \(E\) for Gaussian perimeter probability, \(m=Es,\ Q=Eq,\ X=1-Q,\ a=1/Eu,\ A_0=a/b,\ \Lambda=X-ba\), \(M=EA,\ Z=EA^2,\ D=M-bZ\), extending A by zero on the normal. Define
\[
 S^2+bxS=1,\quad S=S(x)>0,\quad {\cal D}=(s+1)(s-S)^2,\quad H_0=E(s+1)(s-1)^2.
\]
Put \(I_*=[u_*,v_*]=[1/\sqrt k,1/\sqrt{k-1}],\ \chi=\operatorname{clip}(x,I_*),\ h=x-\chi\). Then \(.064<u_*<v_*\le.10,\ v_*-u_*<.0005\) by R139 and S98s (\(1/\sqrt k<b\le(1+.413/k)/\sqrt k\)). Moreover \(x\ge b/2\) by Cauchy on the principal list and R27.

Here is the result, with \(W=w{\cal B}_\theta\) as in T145, **no change on the tail**:
\[
 \boxed{\quad .49^2\Lambda\le .998\,E[(W+.012)G+c h^2+
             \min\{.02(s-1)_+^4,.11s\}+.006K+.003{\cal D}].\quad}      \tag{146.1}
\]
Use the first applicable row by increasing x, each right endpoint included. For the last two rows choose by \(A_0\le.68\) (case I) versus \(A_0>.68\) (II). The j and e columns are proof parameters.
\[
\begin{array}{c|rrrrr}
 x\le&w&\theta&c&j&e\\\hline
 .10&.705&1.14&.10&0&0\\
 .15&.710&1.08&.10&0&0\\
 .20&.660&.79&.10&.024&.028\\
 .25&.535&.98&.10&.088&.053\\
 .30&.470&.91&.10&.145&.027\\
 .35&.360&.78&.10&.197&.049\\
 .38&.340&.74&.10&.245&.035\\
 .40&.280&.60&.10&.274&.060\\
 .45&.265&.52&.10&.292&.063\\
 .50&.230&.48&.10&.335&.085\\
 1\ (\mathrm I)&0&0&.25&.380&*\\
 1\ (\mathrm {II})&0&0&.15&.380&*
\end{array}
\]
The first W is the R180 interpolated rebate; the remaining nonzero W's are real-angle rebates of T145–145a. The height and mixed radial costs are distinct from those angular gains.

## 1. Directional concentration with a spectral floor

Write \(L\) for an arbitrary constant ambient matrix with \(|L|_F=1,\ L:D=0,\ t=\operatorname{tr} LDL^\top/(.472 b)\ge1\), and \(y=L:\alpha\). Use V107 and (107.1):
\[
 m>.9879,\ Q>.9877,\quad Z\prec .111I,\quad Z\prec .45 M,\quad M\succ .495b I,
 \qquad D\succ .472b I,\quad E qx^2<.0219.
\]
In particular \(M^2\preceq Z,\ E\nu\nu^\top\preceq Z/.955\) (T125), and \(\operatorname{tr} LZL^\top \le .45\cdot.472b\, t/.955<.02225t\).
As in T141 define
\(W_0=\alpha+x\nu\nu^\top,\ C_0=Es W_0/m,\ N=Eq|W_0-C_0|^2\).
We have
\[
 \|C_0\|_{\rm op}\le(\sqrt{.111}+\sqrt{.0219\cdot.111/.955})/.9879 <.39,
 \qquad |C_0|_F^2<1.06.
\]
For the latter use V107 §3, or Jensen and \(\sqrt{Ex^2}\le\sqrt{.0219}+\sqrt{H_0}\). We claim
\[
 N\le(3.44 EK+.306 H_0)/1.875.                                      \tag{146.2}
\]
Indeed in (95.1) retain the negative term \(-K|W_0-C_0|^2\) from the even ground test. The net coefficient from \(q|\nabla x|^2\) is now at most 1.20 times K. If \(p=\|\alpha\|_{\rm op}\), then \(|W_0-C_0|^2\ge(p-.39)_+^2+(x-.39)_+^2\) using the top eigenvector and the normal. Thus it suffices that \(9x(p-x)-(p-.39)_+^2\le1.20\). At fixed x this increases up to \(p=x^{1/3}\) since \(9p^3\ge2(p-.39)\). At \(p=x^{1/3}\) use \(9p^4(1-p^2)\) evaluated at .72, then .76, then its global bound \(4/3\), on the intervals cut by .72 and .76; subtract respectively zero, \(.33^2,.37^2\). The corrected derivative of \(W_0\) contributes the other \(K+2G\) as before and \(EG\le.62 EK\).

We need only a directional version of the normal projection. With \(e_L=L:C_0\), and \(\Pi=I-\nu\nu^\top\),
\[
 y-e_L=L^\top:(W_0-C_0)\Pi -\nu^\top L C_0\nu,\qquad
 \|s(y-e_L)\|_2\le\sqrt N+\|s L C_0\nu\|_2 .
\]
The **transpose** in the first formula matters: no commuting hypothesis is needed. Put \(\mu=.495 b\). Since \(M\succeq\mu I,\ \|M\|_{\rm op}<.334\),
\[
 |L(M-\mu I)|_F^2\le .334\,\operatorname{tr}L(M-\mu I)L^\top
 \le .334\cdot.0495(t-1)
\]
by \(M\preceq D/.955\). Also
\(|L E(sx\nu\nu^\top)|_F\le\sqrt{.0219\cdot.02225\,t/.955}\).
Consequently
\[
 \|s L C_0\nu\|_2\le
 [.0495\sqrt{.02225t}+\sqrt{.111}\,(\sqrt{.334\cdot.0495(t-1)}
                 +\sqrt{.0219\cdot.02225t/.955})]/.9879
 <.0151\sqrt t+.0435\sqrt{t-1}.
\]
Since \(Esy=b L:Z,\ |L:Z|^2\le Q\,\operatorname{tr} LZL^\top\), we get \(|Eqy|\le .1\sqrt{.02225 t}+\sqrt{H_0 Eqy^2}\). Taking the optimal q-weighted center, then Cauchy with weights \((.86,.115,.025)\), gives
\[
 .976\,Eq y^2\le N/.86+(.0151^2/.115+.00046)t+
                             (.0435^2/.025)(t-1).                     \tag{146.3}
\]
We used \(2H_0/Q<.024\). The angular field
\[
 J=(\arcsin(\min(x,.50)^{1/3})-.536)_+
\]
satisfies **\(J\ge j\) in the table**, and \(EqJ^2\le (EK+.036H_0)/1.875\). Indeed use the concave unshifted arcsine map j of T141, with \(q|\nabla j|^2\le K\), and \(E qx/Q\le(.12+\sqrt{.01175\cdot.0219/2})/.9877\), whose j value is below .536. Its oscillation is below .60 by \(x\ge b/2>.0325\). Apply (141.2) with denominator 1.875 to the s-centered j and use the best q-center. All inverse-sine comparisons can be checked by the alternating sine series through powers 11 and 13.

## 2. Freezing both ends of the node interval

Put \(g=\chi S(x)\), \(\tau=Esg/m\). We claim
\[
 N_g:=E q(g-\tau)^2\le (.00173 EK+.000019 E{\cal D})/1.875 .
\]
Indeed the normalized angular Simons equation gives exactly
\[
 Eq|\nabla\chi|^2
 =3 E(\chi-u_*)[b s^3 V+xK-2\operatorname{tr}\alpha(\nabla A-\alpha\nabla s)^2].
\]
The trace notation includes summation over derivative directions. To see the identity use
\(\mathscr D_{q}\alpha=-b s(\alpha^2-x\alpha)-(K/q)\alpha\),
where \(\mathscr D_q\) adds \(2\nabla\log s\) drift to the Gaussian Laplacian. Apply this operator to \(\operatorname{tr}\alpha^3\), multiply by \(\chi-u_*\), and integrate by parts. The clip is Lipschitz, and the gradient of x vanishes a.e. on its two threshold levels. Since \(|g'|\le1\) on \(I_*\) and \(|g'|\le.005\) outside, and \(Es^3 V\le2 EG+.1E{\cal D}\) (split at .5, use \(V\le4/27,\ S\ge.95\)), this gives
\[
 E q|\nabla g|^2
 \le .0015[(1+.124)EK+.01 E{\cal D}]+ .005^2(4/3)EK.
\]
Now use the ground test with \(\operatorname{osc}g\le.0055\) and \(s^3\le1.25q+{\cal D}\) as in (141.2).

Set \(\Gamma=A^2-sx A\) as in T141. The reset is the exact identity
\[
 (1-b\tau)L:Z
 =E[\Gamma:L+(q h+s\chi(s-S))y]+E[s(g-\tau)y].                     \tag{146.4}
\]
Only the last term needs a variance estimate. The moving radial displacement \(s\chi(s-S)\) travels with h instead of being estimated by global variance. By Cauchy the last term squared is at most
\[
 .323 E y^2\,E[.006K+.00006{\cal D}],
 \quad\text{since}\quad
 \frac{.00173/.006+.000019/.00006}{1.875}<.323 .
\]
Hence .00294 of the \({\cal D}\) coefficient remains available for the main term.

## 3. Pointwise directional price

Take \((P,F)=(31,18)\) in case I, \((42,30)\) in case II. Put
\[
 \begin{split}
 d_0&=1.41+1.95(q-1)+8.5(s-1)^2(s+1)+P q J^2,\qquad
 d_1=(1+s)(d_0+16q)-(500/147)q,\\
 {\cal R}&=d_0+F G+16 q y^2,\qquad T=\min\{.02(s-1)_+^4,.11s\},\\
 {\cal S}&=(W+.012)G+c h^2+T+.00294{\cal D}.
 \end{split}
\]
Then pointwise
\[
                 |\Gamma:L+(qh+s\chi(s-S))y|^2\le{\cal R}{\cal S}. \tag{146.5}
\]
Indeed use orthogonality of \(\Gamma\) and \(\alpha\), with their two directions priced by \(d_0+FG,\ d_0+16q\), respectively. The resulting scalar factor is at most
\[
 \frac G{d_0+FG}+\frac{q^2 h^2(1+s)}{d_1}+.00294{\cal D},
\]
by Cauchy since \(\chi^2/.00294\le500/147\). As in (141.7), optimizing the first term minus \((W+.012)G\) over all \(G\ge0\) shows that the following suffice:
\[
 d_0>0,\quad d_0(W+.012)\ge(1-e)^2,\quad
 [F(c h^2+T)-e^2]d_1\ge F h^2 q^2(1+s).                              \tag{146.6}
\]
The first sign gives \(d_1>0\); increasing P,F only helps, so in the common rows use case I. In the last two rows let \(r=s-1\) and take e on the three intervals cut at \(s=.75,1.50\) as
\[
 (\ .785,\quad .740-.290r-.190r^2,\quad .53\ )\quad\text{and}\quad
 (\ .769,\quad .702-.310r-.230r^2,\quad .53\ ),
\]
respectively. Either branch is allowed at a cut.

Here are exact short coefficient checks. Replace J by j, and use \(W\ge wN_w/P_w\) from T141:
\[
 (N_w,P_w)=
 \begin{cases}
 (16,(1+q)^2(3+q)),&s\le1,\\
 (q^2+\theta q(q-1)+\theta^2(q-1)^2/2,s^9),&s\ge1 .
 \end{cases}
\]
Check \((.012P_w+wN_w)d_0-(1-e)^2P_w\), and then the left minus right of the last sign at both choices for T. For that polynomial take \(|h|\) at the two endpoints \(0,.10\) in the first row, and \(\max(0,l-.10),r'-.064\) in subsequent rows with angle endpoints \(l,r'\); the sign is affine in \(h^2\). A positive first polynomial implies \(d_0>0\), and because the last coefficient multiplying \(d_1\) must then be nonnegative if the sign passes, the substitution \(J\ge j\) is legitimate. Using degree-16 Bernstein coefficients on intervals cut by \(0,.5,.75,1,1.25,1.5,1.75,2,3\), and ordinary powers of \(s-3\) beyond, the respective lower bounds are
\[
 \begin{array}{rr}
 .010&0\\ .018&0\\ .0024&.009\\ .00084&.0062\\ .043&.221\\
 .044&.046\\ .102&.503\\ .102&.535\\ .102&.025\\ .102&.0024\\
 .0021&.052\\ .00089&.224
 \end{array}.
\]
Here use T141's binomial convention; the accompanying exact script is just a replay of these two one-variable signs.

## 4. Correlated integration

Let \(\mathscr P={\cal S}+.006K+.00006{\cal D}\). From (146.4)–(146.5) and Cauchy,
\[
 (1-b\tau)^2(L:Z)^2\le (E{\cal R}+.323 E y^2)\,E\mathscr P .
\]
Since \(E y^2\le1.6 Eq y^2+(8/3)H_0\), the first factor is at most
\[
 1.41-1.95X+9.37H_0+P(K_0+.036H_0)/1.875+.62F K_0+16.52 Eq y^2,
 \qquad K_0=EK .
\]
Substitute (146.2)–(146.3), then divide by \(t\ge1\). The coefficient of \(t-1\) before division, after splitting the linear t term, is at most
\[
 16.52(.0151^2/.115+.00046+.0435^2/.025)/.976 <1.323 .
\]
It therefore suffices to check the value at \(t=1\). In the notation of V107
\(k_0=K_0/b^2,\ h_0=H_0/b^2,\ l_0=\Lambda/b^2,\ T_0=E\operatorname{tr}A(A-aI)^2/b\), we need to bound
\[
 C_0'+b^2[C_1 k_0+C_2 h_0-1.95(.5+l_0)]
\]
where
\[
 \begin{split}
 C_0'&=1.41+(16.52/.976)(.0151^2/.115+.00046),\quad A'=16.52/(.976\cdot.86),\\
 C_1&=(3.44 A'+P)/1.875+.62F,\qquad
 C_2=9.37+(.306 A'+.036P)/1.875.
 \end{split}
\]
Now use precisely the **joint** constraints in V107:
\[
 k_0\le T_0+.014,\quad h_0\le l_0+.014+\sqrt{l_0(T_0+.014-k_0)},
 \quad l_0\le1.05 T_0,\qquad T_0<.590,\quad T_0+A_0<1.20 .
\]
Thus \(T_0<T_*=.590,.520\) in cases I and II. Completing the square in \(\sqrt{T_0+.014-k_0}\) and using monotonicity in \(l_0\) bounds the expression above by
\[
 C_0'+.01\left[
 C_1(T_*+.014)+C_2(.014)-.975+
      (C_2+C_2^2/(4C_1)-1.95)\,1.05 T_*\right].
\]
This gives \(<1.9026,1.9209\), respectively. The V88–90 directional formula \(\Lambda\le\sup_L (L:Z)^2/(.472t)\), together with \(1-b\tau\ge.99\) and \(.49^2(1.9209)/(.472\cdot.99^2)<.998\), proves (146.1).

The retained correlation between the radial and angular moments, the spectral floor in the right projection, and clipping to both endpoints in (146.4) are used here. No assertion that the remaining scalar or gradient signs hold on this pressure strip is implied.