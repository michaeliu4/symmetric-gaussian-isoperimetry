# R164. Normal-slot recovery and upper-support rank

Use V130, R161, R159 and T157 §§1–2 at covering pressure \(.15\le b\le.20\). Then at a positive T133 maximizing paired-hazard contact the following **necessary** bounds hold:
\[
 d a^2<
 \begin{cases}
 1.310-.20(y-.79),&.79\le y\le .86,\\
 1.265-.70(y-.86),&.86\le y\le1 .
 \end{cases}
\]
Both apply at .86. These do not imply a pressure exclusion.

## 1. The floor should retain the normal

Take any unit direction e. Put \(S_e=E(\nu\cdot e)^2,\ t_e=E(\nu\cdot e)(x_{\rm pos}\cdot e)\) and \(M_e=e^\top M e=t_e-bS_e\). By S80 and Cauchy,
\[
 t_e\ge b(1+2S_e)/(2+X),\qquad t_e^2\le S_e(1-S_e+bt_e).
\]
Indeed the second factor is \(E(x_{\rm pos}\cdot e)^2\). Suppose \(y\ge.79\). Then (159.4) at \(c=.73\) from V130 gives \(L\le1.733(1-y)\), so \(X=b^2(y+L)\le1.154 b^2<.0462\).

Since \(t^2/(1-S_e+bt)\) increases with t, substitute the lower bound. The resulting function of \(S_e\),
\[
 \frac{b^2}{(2+X)^2}
 \frac{(1+2S_e)^2}{1-S_e+b^2(1+2S_e)/(2+X)},
\]
increases, giving \(S_e\ge b^2/4.28\) by its value at zero. Therefore \(b^2/(2+X)\le2.14S_e\), and the fraction is at least one because \(1+1.14 S_e+4.28 S_e^2\le (1+2 S_e)^2\). We conclude
\[
 \frac{M_e}{1-S_e}\ \ge\ \frac{b}{2+X}
 \left[1+\frac{(1-X)S_e}{1-S_e}\right]\ge b\,\frac{1+.227 b^2}{2+1.154 b^2}
 >.4931 b .
\]
Here \(.9538/(2.0462)^2>.227\). This improves the **tangent-slot** floor, not the operator floor on \(M\).

## 2. Direct variance

Suppose either stated inequality fails, hence \(1.167\le d a^2<1.33\). V130 gives
\[
 \mu/b\le\frac{1.174+.20\cdot.340/\sqrt{.949}}{2\cdot.949-\sqrt{.949}}
 <1.35,\qquad
 |C|^2<1.052,\quad |C^\circ|^2<.34,\quad \operatorname{tr} C/n<.18
\]
using R161's augmented mean C. Indeed \(|C|^2\le1+.04(2.07-.79)\); as in R161, \(.989<a\operatorname{tr} C\le 1+.04(\sqrt{2.07}-1)\), and \(1.167\le na^2<1.37\).

With \(R=T-k,\ D=.62 k-EG/b^2\), R161 §1 gives
\[
 j\le\frac{2\cdot1.065}{1.75}(.371k+2D+.2H_*)+
               \frac{(1+1/.065)\cdot.270^2}{.96}R .
\]
In (161.2) spend \(.17 j_B+.13j\) on the two radicals, so
\[
 1.9532 V\le 1.17(1.24 k-2D+T)+1.30j+
            [1.052+.34/.17+.4\cdot.18+.18^2/.13] L .
\]
Add 6.21 times
\[
 T\le .35V_A+(.62k-D)/1.40+.155L+(.04/.46)j .
\]
After \(T=k+R\) and the bound on j, the coefficients on \(k,D,R,H_*\) are below
\(-.008,-2.296,-2.750,.448\) respectively. Thus
\[
 V_*/b^2\le V\le1.113V_A+2.460 L ,
\]
by \(H_*\le L+\sqrt{LR/.96}\) and completion in \(\sqrt R\) as in R161.

## 3. Two short signs

Take the R161 §4 comparison with \(g=.4931,\ w=2.137-2.10 y,\ X_*\) the asserted upper bound minus 1, \(A=1.113,\ F=2.460\), and \(C_1,D_0,e,\epsilon,J_1\) as defined there. Over \(.79\le y\le1,\ .15\le b\le.20\) the tensor Bernstein minima of \(J_1,\ C_1-A b^2 J_1\) at degrees \((4,3),(4,5)\) exceed 1.5727 and 1.0422 respectively. By (159.1) we need
\[
 0\ge C_1[X_*+B-\epsilon(1-B)-e(1+b/\omega)(1-y)-(D_0b^2-be/\omega)L]
       -J_1 b^2[A(X_*+B-b^2L)+F L] .
\]
But the degree \((5,7)\) tensor Bernstein minima at the four endpoints are strictly above
\[
 \begin{array}{cc|rr}
 \omega&L&[.79,.86]&[.86,1]\\\hline
 .657&0&.000577&.000057\\
 .657&1.733(1-y)&.006592&.021981\\
 .76&0&.006925&.007008\\
 .76&1.733(1-y)&.001939&.016885
 \end{array}
\]
by the same coefficient rule as R161, a contradiction.