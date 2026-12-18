# V123. The projection turns the cubic blend into a better conditional mean

Take the V120 setting at a T133 positive contact, \(.10<b\le.15\), using V117–119. Use \(r=\beta^2(1+.18(1-\beta))\), \(\beta=\min(1,(z-.15)_+/.78)\), \(f=r f_L+(1-r)F,\ F=.32+.67s\), \(f_L\) exactly V120. Then
\[
 \boxed{\quad Ef<.517572 .\quad}
\]
In fact here are stronger upper bounds given lower bounds Y on \(y=a/b\):
    
    Y      .78     .79     .80     .81     .82     .83     .84     .85     .86     .87     .88     .89     .90     .91     .92     .93     .94
    Ef < .51676  .51603  .51530  .51456  .51383  .51310  .51238  .51165  .51092  .51019  .50946  .50873  .50801  .50728  .50655  .50583  .50510

**Projection.** V117 (117.4) with \(c=.55\) gives \(L\le1.551(1-y)\). Further, (117.3) in its sharper form preceding the substitution \(V_A\le2y-1\) implies
\[
 T-k\le\sqrt{.62\cdot .4025 k}-k+.15(.63L+j/2.52)+.0225L
      \le.082+.117L .
\]
Indeed V118 gives \(V_A<.38+.0225\), and \(j\le1.29k+.175h+.130\) by V117 (§3 improved j bound, valid since V119 is stronger than its inputs). The last step is the elementary maximum of \(a\sqrt k-dk\), using \(h\le.600\). This gives
\[
 h\le .033+L+\sqrt{L(T-k)/.9775}
 \le .033+1.31L+(.082+.117L)/(4\cdot.31\cdot.9775)<.101+1.407L .
\]

**Majorant.** Take \(c_0=.0225-B,\ w=p-1+c_0=sz-.9775\), and put
\[
 d_0=.5035+.2985(q-1)+1.7461(s+1)(s-1)^2,\quad
 j_0=-.3348-1.486(q-1),\qquad g=2.804 .
\]
Then \(f\le d_0+j_0 w+g w^2\). To check, for \(0\le s\le4\) the \(\beta=1\) part is immediate from \(g(d_0-f_L)-j_0^2/4\ge0\). On the interpolation interval use the **quadratic minorant**
\[
 \beta^2(1-\beta)\ge(2t\beta-t^2)(1-\beta),
 \quad t=\begin{cases}0&s\le.70\\ .875&s>.70.\end{cases}
\]
Set \(U=.9775-.15s,\ J=.78s,\ D=F-f_L\); \(w=J\beta-U\). It suffices that \(4AC-B_1^2\ge0\) for
\[
 A=gJ^2+(1-.36t)D,\quad B_1=(j_0-2gU)J+.18(2t+t^2)D,\quad
 C=d_0-j_0U+gU^2-F-.18 t^2D.
\]
Both scalar signs have nonnegative Bernstein coefficients at ordinary degree on the intervals cut by \(0,.70,.96,.97,1.025,1.07,1.08,4\); the first minimum exceeds .0000745 and the only structural zero is at s=0 on the second. The \(\beta=0\) side follows since \(2gU-j_0>0\). For \(s\ge4\), \(w\le1.175s-.9775\) by V118, below the quadratic vertex. Substituting this bound into the majorant minus F gives positive coefficients about 4 (cubic coefficient .00005), and \(F\ge f\).

**Expectation.** As in V110, \(E(p-1)=0,\ E(q-1)(p-1)=\Lambda,\ E(p-1)^2\le\Lambda/2\). Therefore, with \(\xi=b^2,\ X=\xi(y+L)\),
\[
 Ef\le .5035-.2985X+1.7461\xi h-.3348c_0
      -1.486(\xi L-c_0 X)+2.804(\xi L/2+c_0^2).
\]
Use \(h\le\min(.600,.101+1.407L),\ 0\le L\le L_+=\min(.451,1.551(1-Y))\). This is piecewise affine in L, convex in y by \(2.804>1.486\). The quadratic coefficient in \(\xi\) is \(y(1.318y-1.486L)\). When negative one has \(y<.509,\ L>.443\), so the h envelope is .600. Then the linear coefficient \(1.7461 h-.056445y-.349065L>.86\) and the quadratic coefficient is greater than \(-.02\), making the polynomial increasing in \(\xi\). Otherwise it is convex in that variable. Taking \(L=0,L_+,\min(L_+,.499/1.407)\) and \(y=Y,1;\xi=.01,.0225\) proves every tabulated bound by rational arithmetic; use \(Y=.50\) for the absolute bound. The few univariate signs and substitutions are reproduced in variations-V123.py.
