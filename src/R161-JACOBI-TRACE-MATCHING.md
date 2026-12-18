# R161. Jacobi trace matching for the moving tangent

At an R159/V129 contact, \(.15\le b\le.20\), the normalized rank satisfies
\[
                             d a^2<1.33 .
\]
This is a necessary integrated constraint, not exclusion. The structural estimate is (161.2) below. It uses two facts about the same augmented shape tensor: its angular derivative enjoys the joint G170 improvement, and its trace, up to a constant and a scalar correction, is **already in the nullspace** of the support-centered form.

## 1. The scalar mismatch without a cubic constant

Keep V129 notation, writing \(\chi=\mathrm{tr}\,\alpha^3,\ \theta=s\chi,\ B=ab,\ t=\sqrt{1-B}\),
\[
 D=.62k-EG/b^2,\quad R=T-k,\quad
 H_*=E(s-t)^2(s+t)/b^2,\quad \mu=Eq\chi/Q .
\]
The positive form \(J\) is that in V117. In particular \(J(u,\cdot)=0,\ J(1,1)=b^2L\) and \(J(f,f)\ge 2Ef^2\) if \(Ef=0\). We have
\[
 0\le J(s,s)/b^2\le R/.96,\quad H_*\le L+\sqrt{LR/.96},\quad
 \mu\le.351,\quad
 N_\chi=Eq(\chi-\mu)^2/b^2\le(.371k+2D+.20H_*)/1.75
\]
by V129 §1, V119 §1 and G170.

Instead of charging the third moment in (129.1), center at the constant \(\mu\) before applying the ground calculation. This gives
\[
 J(s(\chi-\mu),s(\chi-\mu))/b^2\le .371k+2D+.20H_*+.25N_\chi .
\]
Indeed in the ground formula (117.2) the negative terms may be dropped, the derivative of \(\chi-\mu\) is unchanged, and
\(s^3\chi(\chi-\mu)^2\le1.25q(\chi-\mu)^2+(s-t)^2(s+t)\).
By positive-form Young with coefficients \(9/8,9\) on \(s(\chi-\mu),\mu s\) we conclude
\[
 j=J(\theta,\theta)/b^2\le .477 k+2.575D+.258H_*+1.16R .          \tag{161.1}
\]
Here the k coefficient before rounding is exactly .477. This removes the standalone cubic constant even if \(R\) is tiny.

## 2. The augmented tensor

Define
\[
 \mathcal B=A+\theta\nu\nu^\top=sW_0,\qquad C=E\mathcal B,\quad
 V=E|\mathcal B-C|^2/b^2,\qquad v_\theta=\operatorname{Var}\theta/b^2.
\]
For matrix fields sum J on ambient entries. Then
\[
 \begin{aligned}
 j_B&:=J(\mathcal B,\mathcal B)/b^2
       = 2(.62k-D)+j+T+B(V-L-v_\theta),\\
 2V &\le j_B+ |C|^2L+2|C^\circ|\sqrt{Lj_B}
                    +2(\operatorname{tr} C/n)(bL+\sqrt{Lj}).
 \end{aligned}                                                       \tag{161.2}
\]
For the first equality apply the ground formula to \(sW_0\), subtracting the formula for \(\theta\). G170 gives exactly
\[
 j_B-j=2EG/b^2+\zeta/b-y(|C|^2-(E\theta)^2),
\]
since \(|W_0|^2=1+\chi^2\) and the standalone K term cancels. Use
\(|C|^2=Q+(E\theta)^2+b^2(v_\theta-V)\),
\(\zeta/b=y+T-b^2 y(y+2L)\).
For the inequality expand \(J(\mathcal B-C,\mathcal B-C)\ge2b^2V\). The mixed term against \(C^\circ=C-(\operatorname{tr}C/n)I\) costs \(2 |C^\circ|\sqrt{Lj_B}\). Against its scalar part use \(\operatorname{tr}\mathcal B=u-b+\theta\) and \(J(u,1)=0\). This proves both formulas, independent of pressure range whenever the stated form and geometric identities hold.

## 3. A linear variance budget

Suppose \(da^2\ge1.33\). From S80 use \(da^2\le2y\) as in V129 §1 (this does **not** need the 1.375 bound). For the second pass assume \(da^2<1.375\); the first pass establishing this is specified below. Thus \(y\ge.665\). R159 yields
\[
 |C|^2\le Q+b^2\mathcal Y<1.114,\qquad
 \operatorname{tr}C/n<.156,\qquad |C^\circ|^2<.426.
\]
Indeed \(a\operatorname{tr}C=1-B+aE\theta\le1+.04(\sqrt{3.5}-1)\) and \(na^2\ge1.33\). Conversely \(H\theta\ge q\) by pointwise Cauchy for the positive tangent eigenvalues, so \(E\theta\ge a m^2\), and \(a\operatorname{tr}C\ge1-.04\max_{[0,1]}(y-.942^2y^2)>.988\). Thus \(|C^\circ|^2<1.114-.988^2/1.415\).

In the second line of (161.2) spend \(.25 j_B+.15j\) on the two radicals. Using the first line gives
\[
 1.95 V\le 1.25(1.24k-2D+T)+1.40j+
      [1.114+.426/.25+.4\cdot.156+.156^2/.15]L .
\]
By the V117 signed projection as used in (129.2), \(V_A=da^2-1+B-b^2L\) gives
\[
 T\le.36 V_A+(.62k-D)/1.44+.15L+j/11 .
\]
Add 6.60 times this inequality. Substituting \(T=k+R\) and (161.1) with coefficient exactly \(2\), the k,D coefficients are negative. The result is
\[
 \begin{aligned}
 1.95V&\le2.376 V_A+
       [1.114+.426/.25+.4\cdot.156+.156^2/.15+.99]L
       +.516 H_*-3.03 R,\\
 V_* /b^2&\le V\le 1.219V_A+2.35L .                          \tag{161.3}
 \end{aligned}
\]
Use \(.516H_*-3.03R\le [.516+.516^2/(4\cdot .96\cdot 3.03)]L\). For \(V_*\), the T157 minimum of \(E|A-\Pi R'|^2\) over symmetric matrices, take \(R'=C\) and use \(\Pi\mathcal B=A\).

## 4. A single affine choice

Use V129 §3, \(g=.484,\ w=1.328-1.08y\); the floor there uses only \(M\succeq gb(I-S)\). Keep
\[
 e=(1/g+b)(1-w)^2,\quad \epsilon=(1+by)(y/g-1)w^2,\quad
 D_0=1+2w(y/g-1)+w^2[1-(2+by)y/g],\quad
 C_1=(1+gb)^2,\quad J_1=C_1D_0+e(y-g)[2+b(g+y)].
\]
For \(X_*=da^2-1\), T157 and R159 force
\[
 C_1[X_*+B-\epsilon(1-B)-e(1+b/\omega)(1-y)-(D_0b^2-be/\omega)L]\le J_1 V_* .
\]
Here \(J_1>1.0014,\ C_1-1.219 b^2 J_1>1.0520\), by tensor Bernstein coefficients of degrees \((4,3),(4,5)\) in \((y,b)\in[.665,1]\times[.15,.20]\). Hence (161.3) and \(X_*\ge.33\) imply
\[
 0\ge C_1[.33+B-\epsilon(1-B)-e(1+b/\omega)(1-y)-(D_0b^2-be/\omega)L]
       -J_1 b^2[1.219(.33+B-b^2L)+2.35L].
\]
The right side is separately affine in \(1/\omega,L\), with \(.657\le\omega\le.76\), \(0\le L\le2.284(1-y)\). Its Bernstein lower bounds at degrees \((5,7)\), with the same rule as V129 §3, are
\[
\begin{array}{cc|rr}
 \omega&L&[.665,.772]&[.772,1]\\\hline
 .657&0&.000909&.003490\\
 .657&2.284(1-y)&.009059&.013868\\
 .76&0&.007484&.010049\\
 .76&2.284(1-y)&.000616&.005446
\end{array}
\]
To avoid any dependence on T157 §3 or V129's 1.375 conclusion, first run the same argument with \(da^2\le2\). Replace the bound \(.426\) on \(|C^\circ|^2\) by \(.636\), since \(1.114-.988^2/2.04<.636\); the coefficient of L in (161.3) becomes \(2.78\). The same last polynomial with \(.33\) replaced by \(.36\) and \(2.35\) replaced by \(2.78\) has all eight minima above .02026. Thus \(da^2<1.36\). The stated second pass now proves the claim. Only V129 §1's elementary inputs, its definitions in §3, T157 §§1–2, and their predecessors are used.

**Independent review.** Stability and Variations cold-read the coupled augmented trace, both bootstrap passes, and the slope/variance constants. The coordinator independently reproduced every directed coefficient margin as attached. This uses the corrected T157/V129 interfaces, and the direct Jacobi proof in §§2–4 does not depend on the variance bound in T157 §3.