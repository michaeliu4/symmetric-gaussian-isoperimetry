# R163. Moving-tangent normalized rank through one-quarter pressure

At a T133 hypothetical positive maximizing contact with \(.20\le b\le.25\), R162 and R161's trace matching imply
\[
                           d a^2<1.13+1.20 b .                        \tag{163.1}
\]
In particular \(da^2<1.394\) through .22 and \(da^2<1.43\) through .25. These are necessary bounds, not pressure exclusions.

Assume the opposite. Use R162 notation, so \(B=ab\), \(D=.62 k-EG/b^2\), \(R=T-k\), \(H_*\le L+\sqrt{LR/.9375}\), and \(L<.927\). By S80, \(da^2\le 2y-B(2y-L)\le 2y\), so \(y\ge.685\). Keep R161's \(\mathcal B,C,V,j,j_B\). We have
\[
 |C|^2<1.21,\qquad |C^\circ|^2<.75,\qquad \operatorname{tr}C/n<.20 .
\]
Indeed \(|C|^2\le1+b^2(\mathcal Y-y)\). As in R161, \(a\operatorname{tr}C\le1+.0625(\sqrt{4.025}-1)\), and
\(a\operatorname{tr}C\ge1-.0625/(4\cdot .898^2)>.98\)
by \(m=Es>.898\) from R162 §3 at \(p=.25,c=1.4,T_+=.60\). Use \(1.37\le na^2\le2.0625\).

As \(\mu<.486\), the R162 §1 two-root estimate gives
\[
 j\le\frac{2\cdot1.16}{1.6875}(.371k+2D+.25H_*)+
               \frac{7.25\cdot.486^2}{.9375}R .
\]
In (161.2) spend \(.40j_B+.20j\) on the two radicals to get
\[
 1.9125 V\le 1.40(1.24 k-2D+T)+1.60 j+
           [1.21+.75/.40+.4\cdot.25+.20^2/.20]L .
\]
As in (161.3), add 7.15 times
\[
 T\le .40V_A+(.62k-D)/1.60+(.14+.0625)L+(.0625/.56)j.
\]
Substituting \(T=k+R\) and the bound on j, the resulting coefficients on \(k,D,R,H_*\) are respectively below \(-.020,-.675,-1.369,.825\). Thus
\[
 V_*/b^2\le V\le 1.50V_A+3.03L ,
 \qquad V_A=da^2-1+B-b^2 L ,
\]
since the L coefficient after completing in \(\sqrt R\) is at most
\([1.21+.75/.40+.10+.20+7.15\cdot.2025+.825+.825^2/(4\cdot1.369\cdot .9375)]/1.9125<3.03\).
As in R161 only T157 §§1–2 are needed.

Now apply the R161 §4 last comparison with
\[
 g=.476,\quad w=2.40-2.5y,\quad
 X_*=.13+1.20 b,\quad A=1.50,\quad F=3.03,\qquad
 \omega\in[.597,.76],\quad 0\le L\le 2.410(1-y)
\]
from B119/R162. Indeed the T157 tangent-slot mean floor needs only \(1/(2+X)\ge g\) by S80, and \(X<.097\). With \(C_1,J_1,\epsilon,e,D_0\) defined by R161 §4, on \(y\in[.685,1], b\in[.20,.25]\) the degrees \((4,3),(4,5)\) tensor Bernstein minima give \(J_1>.85187,\ C_1-A b^2 J_1>.83395\). Hence (163.1)'s negation requires
\[
 0\ge C_1[X_*+B-\epsilon(1-B)-e(1+b/\omega)(1-y)-(D_0b^2-be/\omega)L]
       -J_1 b^2[A(X_*+B-b^2L)+F L].
\]
Exactly the same degrees \((5,7)\) signs as R161 (positive tensor coefficients, y now split at .758) give strict lower bounds
\[
 \begin{array}{cc|rr}
 \omega&L&[.685,.758]&[.758,1]\\\hline
 .597&0&.02253&.01115\\
 .597&2.410(1-y)&.01548&.02108\\
 .76&0&.03429&.02631\\
 .76&2.410(1-y)&.00134&.00362
 \end{array}
\]
at all four endpoints, a contradiction.