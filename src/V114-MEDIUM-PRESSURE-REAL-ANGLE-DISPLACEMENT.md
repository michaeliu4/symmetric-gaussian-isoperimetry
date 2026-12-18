# V114. Displacement and hinge on the real-angle band .15–.30

Use V109, V110's amended r and .516, and assume
\[
             .15<x\le.30,\qquad 0<s\le1.70 .
\]
We prove the scalar inequality of (109.1) here from R190, R191, V113. Precisely, starting with the **unblended** low comparison against the real-angle kernel and the T146 prices excluding W, we require the following extra reserve:
\[
             c(x-.10)^2,\qquad
             c=.015\ \ (x\le.165),\qquad c=.020\ \ (x>.165).
\]
R191 and R190 give this since the active right angle is \(\ge b\). No derivative estimate is included here.

### 1. Angular reserve versus hinge

Write \(t=\max\alpha_i\), \(V=\sum\alpha_i^4-x^2\), \(g(t)=28(t-.47)_+^4\); this is precisely the active derivative since \(t\le x^{1/3}<.670\). The hinge
\(J_F=\sum_i \alpha_i g(\alpha_i)(\alpha_i-x)\)
satisfies
\[
 J_F\le g(T) T(T-x),\quad T=x^{1/3},\qquad
 J_F\le\frac{g(T)}{T(T-x)}V .
\]
For the first, \(g(t)(t-x)/t^2\) increases above .47, and the weights \(\alpha_i^3\) sum to x. For the second, \(g(t)/(t(t-x))\) increases there by logarithmic differentiation, so use weights \(\alpha_i^2(\alpha_i-x)^2\). Thus for \(s\le .90\) the extra reserve alone pays the hinge: \(b s^3\nu_* J_F\le .06561g(T)T(T-T^3)\le c(T^3-.10)^2\) by degree-eight Bernstein coefficients on [.531,.549] with .015, and [.548,.585], [.584,.630], [.629,.670] with .020 (all \(>.0000319\)). For \(.90\le s\le1\) V113 alone pays the hinge by the second estimate. In fact
\[
             bJ_F\le d_h V,\qquad d_h=(.007,.013,.019)
\]
on the consecutive angle bands ending at .20,.25,.30 by substituting \(T=.585,.630,.670\).

For \(1\le s\le1.70\) use V113 to retain
\[
 4(Y_x-Y_\alpha)-WG-b s^3\nu_* J_F\ \ge\ \rho V ,
\]
where \(\rho\) is respectively
\[
 .013+.275(s-1.10)_+,\quad
 .097+.13(s-1),\quad
 .157+.13(s-1),
\]
**minus** \(d_h s^3\); each difference is nonnegative. Set \(\rho=0\) on the left.

### 2. Change under interpolation

Use local symbols \(F=f_L,\ H=h_L,\ N=f_H-F,\ J=h_H-H,\ j=1-r\), and
\[
 U=F-.516(.93s+.01)>0,\qquad U_B=F-.516(.93s+B),\quad V_f=N+.21414s.
\]
Positivity of U follows directly from both affine formulas. Only \(z<.93\) needs proof. As in V103,
\(f-.516p\ge U_B+jV_f\) and
\((.93-z)(zx-a)\le.415j(.93x-a)\).
For the second, the quotient by j is increasing on the blend interval, and on \(z\le.10\) the left side is increasing (in fact this range is precluded by \(a\le zx\) here). Retaining the positive part, the change from the low trial is at least
\[
 2U^2+j\left[2N((q-1)F+.4885B)+4U_BV_f-.996 b s^3(.93x-a)
 -\delta\{2HJ/(1-bs x)+s(P_H-P_L)\}\right]
 +j^2\left[2V_f^2+(q-1)N^2-\delta J^2/(1-bs x)\right].
\]
This uses \(f_*\ge.4885,\ N\ge0,\ \delta=q-1+bsx\). On \(s\le .90\) the quadratic coefficient is nonnegative. The linear coefficient is at least
\[
 2(q-1)FN+4UV_f-.02779s^3
 -(q-1)[2H(J_+-1.03J_-)+.5289q-p_0]
 -.03s[2.06H J_++ .5419q-p_0] .
\]
Here \(p_0\) is the unshifted low \(sP_0\), \(J_\pm\) nonnegative parts, \(D(.10)\in[-.013,0]\). The last bracket is nonnegative. The polynomial signs follow in degree six on [0,.47] for the negative-J formula and [.46,.90] for positive J (switch \(22/47\)). This suffices below .90.

### 3. Right shoulder

For \(.90\le s\le1.70\), put
\[
 d=1-.03s,\qquad T_0=2HJ/d+.5289q+.013-p_0,\qquad
 T_1=2HJ+.5289q-p_0 .
\]
Both nonnegative since \(J\ge0,\ p_0\le .5289q\) immediately from the trial (on the right drop the negative delay term and use \(1-.905^2+1.06(.75\cdot.905)^2/1.7<.47\), \((.57^2+.0065)/1.8<.19\), grouping the powers \(s^{.2},s^2-s^{.2}\)). The linear and quadratic coefficients above are bounded below by
\[
\begin{split}
 A={}&2N[(q-1)F+.04885a]+4[F-.516(.93s+.10a)]V_f
       -.0996s^3(.93x-a)\\
     &-[(q-1)_++ .10s x]T_0 +(1-q)_+T_1,\\
 L={}&2V_f^2+(q-1)N^2-[(q-1)_++ .03s]J^2/d .
\end{split}
\]
For A bound the two signs of \(q-1\) separately; after the replacements the remaining terms of the lower bound decrease in b at fixed a by \(.977N\le2.064V_f,\ .93x>a\), so take \(b=.10\). If \(z\le.86\) then \(j\ge.16\); otherwise \(V\ge(.86x-a)^2/.581\) by V112's support Cauchy inequality. Hence the following signs suffice:
\[
 L\ge0,\quad A+.32L\ge0,\quad 2U^2+.16(A+.16L)\ge0,\quad
 A\ge0\quad\text{or}\quad 4LC-A^2\ge0 ,
\]
where
\[
 C=2U^2+c(x-.10)^2+\rho(.86x-a)^2/.581 .
\]
The first three signs suffice on the first support piece. On the second the discriminant alternative is checked cellwise. This proves the scalar comparison.

### Exact signs

V114.py gives the full polynomial reconstruction, using tensor Bernstein coefficients at each actual coordinate degree, with integer coefficients after positive denominators are cleared. Use \(c=.015\) throughout the first band. On the left take \(w=s\); on the right use \(w=s^{1/20}\). Multiply A,L by d on the left, \(w^{30}d\) on the right, likewise multiply C and \(2U^2\) before combining the tests. Cut a at .0325,.065,.10; cut x at .15,.165,.18,.20,.225,.25,.275,.30. Check the four formulas in order:
* left on [.90,1] with cuts .95,.975,.992;
* delay on [1,1.00075];
* after delay up to \(s=1.10\) on [1.00074,1.00478], cuts 1.0015,1.003;
* above \(s=1.10\) on [1.00477,1.02689], cuts 1.008,1.013,1.018,1.023.

Extend the polynomial of the appropriate branch throughout each rational overlap. Signs are tested exactly before any display of floating minima.