# R165. A simultaneous normal-slot bound and pressure moments through .22

Adopt the T133 hypothetical positive maximizing contact and the hypotheses and notation of R162, now \(.20\le b\le p=.22\). These are **necessary inequalities**, not an exclusion:
\[
\begin{gathered}
 k\le T<.451,\quad T+y<1.232,\quad \zeta/b<1.185,\quad L\le1.233T,\quad L\le1.855(1-y),\\
 H_*<.738,\quad v<.609,\quad h<.782,\quad Q>.934,\quad m>.951,\qquad
 \mathcal Y<2.32,\quad N_\chi<.423,\quad\sqrt{N_\chi v}<.431,\\
 Z\prec.268 I,\qquad Z\prec.85 M,\qquad M\succ.480b I,\qquad M-b Z\succ.414 bI,\\
 R=T-k<.081+.205L<.196,\qquad E(s-mau)^2\le b^2R/1.9032 .
\end{gathered}
\]
Here \(A=d\nu,\ s=|A|,\ q=s^2,\ a=1/Eu,\ y=a/b,\ B=ab,\ m=Es,\ Q=Eq,\ Z=EA^2=Eq\nu\nu^\top,\ M=EA\). Thus \(v=\mathrm{Var}(s)/b^2,\ h=E(s-1)^2(s+1)/b^2,\ \theta=s\chi=\mathrm{tr}(A^3)/q,\ \mathcal Y=E\theta^2/b^2,\ \zeta=Eq\theta\). Curvature zeros are not an issue on these compact convex cores as in T125.

## 1. Match the two gradient prices

Take any G173 pair \((w,c_0)\), so \(Eq|\nabla\chi|^2/b^2+w z\le c_0 k\), where \(z=E|\Gamma|^2/b^2,\ \Gamma=A^2-\theta A\). In particular \(0\le z\le.62k\) by V93. In R162 §1 put \(r_0=1-p^2=.9516\). For \(0<x\le1/2\) the two roots of the signed projection obey
\[
\begin{aligned}
 T&\le \sqrt{V_A z}+p\sqrt L
 \left[\sqrt{\frac{2(c_0k-wz+pH_*)}{2-1.25p}}+
 \mu\sqrt{R/r_0}\right]+ B L,\\
 V_A&=da^2-1+b^2(y-L)<.394+b^2(y-L),\qquad H_*\le L+\sqrt{LR/r_0}.
\end{aligned}
\]
Here use R163 for \(V_A\) and the centered ground comparison in R162 for the second root, with the improved angular derivative cost. Suppose \(\mu=Eq\chi/Q\le\mu_+\) and \(L\le m_0(1-y)\). Spend \(x V_A+z/(4x)\) and choose the second Young coefficient to **cancel z exactly**. Put
\[
 I=x(.394+p^2),\quad C=\frac{c_0}{4xw},\quad
 F=\frac{p}{4xw},\quad D=F+p\mu_+,\quad
 J=\frac{2xwp^2}{2-1.25p}+F+p^2(1-x-x/m_0).
\]
The result is
\[
               (1-C)T\le I+J L+D\sqrt{LR/r_0}-CR.                \tag{165.1}
\]
Indeed \(b^2(y-x)L\le p^2(1-x)L\) and \(x b^2 y\le x p^2(1-L/m_0)\). This J is a scalar coefficient, not the Jacobi form \(J_{\rm Jac}\).

## 2. Two short quadratic passes

Use \((w,c_0)=(3.2,2.198), x=.42\) in (165.1). Define
\(N=b^{-2}\sup_{|e|=1} E q|(W_0-C_0)e|^2,\ W_0=A/s+\chi\nu\nu^\top,\ C_0=E(s W_0)/m\).
The inputs are \(L\le lT,\ L\le m_0(1-y),\ \mu\le\mu_+,\ \lambda\ge\sqrt{l/r_0}\). The last six entries in each row are strict upper bounds.
\[
\begin{array}{rrrr|rrrrrr}
 l&m_0&\mu_+&\lambda&T&H_*&v&N_\chi&N&\sqrt{N_\chi v}\\\hline
1.404&2.306&.381&1.215&.481&.876&.694&.461&.745&.489\\
1.255&1.920&.319&1.149&.451&.738&.609&.423&.691&.431
\end{array}
\]
The first inputs follow from R162 including its c=1.30, and the second row uses §4 below after the first pass. For direct verification use \(\rho=\sqrt{R/T}\) or zero if \(T=0\),
\[
\begin{aligned}
 g&=1-C-Jl-D\lambda\rho+C\rho^2,\quad A_0=l+\lambda\rho,\quad
 U_0=l/2+\lambda\rho+\rho^2/(2r_0),\\
 f_j&=[j(1-\rho^2)+pA_0]/(2-1.25p).
\end{aligned}
\]
Then \(gT\le I\) and \(H_*,v,N_\chi,N\) are at most T times \(A_0,U_0,f_{4/3},f_{2.374}\), respectively, by R162 §1, V95 and G173's **directional** estimate. Use \(s^3\le1.25q+(s-\sqrt{1-B})^2(s+\sqrt{1-B})\) and \(|(W_0-C_0)e|\le1\) as in V130. Multiply each bound by g and subtract I times the corresponding coefficient, using 1 first and \((1.2f_{4/3}+U_0/1.2)/2\) last. Each of the twelve quadratics is above .00020 on the unit interval by endpoints and interior vertex if present.

To keep the signed support gain, write \(\delta=1-y,\ G_0=2.09(1+p/.597)\). By (162.2),
\[
 G_0\delta\ \ge\ T+.35 L-p\sqrt{LR/r_0}.
\]
With \(\gamma=(1-1/G_0)/(1-C)\), (165.1) and completion in \(\sqrt R\) give
\[
 T+y\le1+\gamma I+
 \left[\gamma J-.35/G_0+\frac{(\gamma D+p/G_0)^2}{4r_0\gamma C}\right]L.
\]
The intercept is below 1.20443 and the two slopes below .05361,.04804 respectively. Therefore \(Q=1-b^2(y+L)>.930,.934\) by \(L\le lT\). When \(y\ge.70\), \(\zeta/b=T+y-b^2 y(y+2L)\) loses at least \(.0196+.056L\); for \(y<.70\) use \(T<.481\). Thus \(\zeta/b<1.185\) in both passes, and \(T+y<1.232\) in the second.

## 3. A joint projection onto the normal and the shape

Here is a general improvement to (95.2). For a unit e put
\[
 t=e^\top Z e,\quad r=E A_{ee}^2,\quad P_e=(\nu\cdot e)^2,\quad
 F=P_e+A_{ee}^2/q .
\]
Then \(r\le t\), \(0\le F\le1\) and \(E qF=t+r\). The tangent tensor \(\Gamma\) is orthogonal to A. Projecting \(\Pi e\otimes\Pi e\) off A leaves squared norm
\((1-P_e)^2-A_{ee}^2/q\le 1-F\). Hence
\[
 t\le b\left[\sqrt{.62 k}\sqrt{1-E F}+\sqrt{\mathcal Y r}\right].
\]
For \(t>b^2v\), splitting \(m=Es\) between \(F,1-F\) gives
\[
 \sqrt{1-EF}\le
 \sqrt{(1-b^2v)(1-t-r)}+b\sqrt{v(t+r)}.                        \tag{165.2}
\]
Indeed Cauchy gives \(m\le\sqrt{(t+r) EF}+\sqrt{(Q-t-r)(1-EF)}\). Divide by \(\sqrt Q\): the angle between the two unit vectors is at most \(\arcsin\sqrt{b^2v/Q}\). Thus the desired upper bound on \(\sqrt{1-EF}\) is the cosine of
\(\arcsin\sqrt{(t+r)/Q}-\arcsin\sqrt{b^2v/Q}\), which increases upon replacing Q by 1 (differentiate, or use monotonicity of the tangent). This also increases when \(b^2v\) is replaced by any upper bound less than t.

## 4. Operators

For the two passes use this table, with lower inputs Q and \(g_0\) (\(M\succeq g_0 b I\)); \(z_0\) is an upper output for \(\|Z\|_{\rm op}\), and c an output for \(Z\prec cM\).
\[
 \begin{array}{rr|rrrrr}
 Q&g_0&\mathcal Y&\mu&z_0&\epsilon&c\\\hline
 .930&.476&2.42&.319&.276&.21&.915\\
 .934&.480&2.32&.314&.268&.18&.850
 \end{array}
\]
Here the \(\mathcal Y,\mu\) entries follow by V119 §3:
\[
 \sqrt Q\,\mu/b\le\frac{1.185+p\sqrt{N_\chi v/Q}}{2\sqrt Q-1},\qquad
 \mathcal Y=N_\chi+Q(\mu/b)^2
\]
using upper bounds on the right and the table floor on Q. The two upper tests for \(\mathcal Y\) are below 2.410,2.315. The first \(g_0\) is R162; the second follows from \(1/[2+.066/(1-.22\cdot.915)]>.480\).

For \(t\ge z_0\) divide the §3 bound by t and keep \(r/t\) fixed. It decreases with t, so test \(t=z_0\). With the upper constants from the tables the right side is increasing in r up to \(r=z_0\), since \(\sqrt{\mathcal Y/z_0}>\sqrt{.62T/(1-2z_0)}\) at those constants. At that endpoint
\[
 p\big[\sqrt{.62 T}\,(\sqrt{(1-p^2v)(1-2z_0)}+p\sqrt{2v z_0})+\sqrt{\mathcal Y z_0}\big]
\]
is below .27521,.26617 respectively, proving the \(z_0\) column. For c use V117 §4 with variance \(v\) as in V130. The upper test
\[
 \frac{p N}{g_0\sqrt{z_0}}\left[\frac{\sqrt{z_0}+pg_0}{c}-r'\right]
 +\frac{(Q-p^2v)r'/(1-\epsilon)+p^2v(1-r')/\epsilon}{Q-z_0}
\]
at \(r'=0,z_0/c^2<1-\epsilon\) is below \((.696,.972),(.695,.991)\) respectively. Thus (159.4) gives the indicated next inputs \(l=1.255,\ m_0=1.920\), then \(l=1.233,\ m_0=1.855\).

Finally V117 with Young .43 gives
\[
 Z\preceq\frac{.691 b^2 I+1.43\cdot .934 M^2/(.934-.268)}
 {1-(1+1/.43)\cdot .0484\cdot.609/(.934-.268)} .
\]
The quadratic for \(M-bZ\) has derivative \(>.46\) up to \(\sqrt{.268}\), and its value at \(.480b\) divided by b exceeds .4145. Also \(m^2=Q-b^2v>.951^2\) and \(L<.557\); using the exact \(h-H_*=y(1-m+b^2L/(1+\sqrt{1-B}))\), or directly the Jacobi pairing in R159, gives \(h\le L+\sqrt{LR/r_0}+y(1-m)\). The first two terms are bounded by \(T A_0<.738\) in §2. Since \(L\le1.855(1-y)\), we have \(y(y+L+v)\le 1+v\), hence \(h<.738+.0484\cdot1.609/1.951<.782\).

## 5. Residual without angular decoupling

Take the second input row in §2, but apply (165.1) with G173 pair \((w,c_0)=(7,4.48)\) and \(x=.16\), giving \(C=1\). Then \(I=.070784,\ J<.14858,\ D<.11929\). Completing with \(D\sqrt{LR/r_0}\le.12R+D^2L/(.48r_0)\) gives \(R<.081+.205 L\). Since \(L<.557\), this is below .196. The final estimate is the exact centering \(2E(s-mau)^2\le J_{\rm Jac}(s,s)\le b^2R/r_0\).


**Independent review.** Stability cold-passed the corrected argument, including twelve quadratic signs (minimal .00020362), the normal-slot projection and the final operator floor (.41456076 before rounding). This is a necessary moment package only.