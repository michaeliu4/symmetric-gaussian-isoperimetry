# G070. A superharmonic normal test and four short-support bounds

Let \(K\) be a smooth compact convex centrally symmetric core, \(H=u-b\), \(u=x\cdot\nu\), \(q=|A|^2\). Suppose that its Gaussian volume is \(m\ge .65\), its probability perimeter satisfies \(P\le j_2(m)=r_2(1-m)\), \(r_2=\sqrt{-2\log(1-m)}\), and \(0<b\le r_2-1/r_2\). In each pressure range below **every mirror axis** has support strictly greater than the indicated \(R\), with no rank or stability hypothesis. For a smooth compact **evenly volume-stable rank-three** core every direction satisfies the same bounds, without assuming mirrors.

| pressure range | \(R\) |
|---|---:|
| \([.707,.73]\) | 1.55 |
| \([.73,.74]\) | 1.51 |
| \([.74,.75]\) | 1.46 |
| \([.75,.77]\) | 1.42 |

Here a mirror axis means a unit vector \(e\) for which reflection in \(e^\perp\) preserves the body. These are precisely the short-radius inputs of S69. Together with that radial argument, the result applies to actual disk contacts; it is not a proof for every pressure or rank.

### Normal angle

Suppose \(|s|\le R\) on the surface, \(s=x\cdot e\), \(z=\nu\cdot e\). For the surface Ornstein–Uhlenbeck operator \(D\),
\[
 Ds=-s+bz,\qquad |\nabla s|^2=1-z^2,\qquad
 Dz=-qz,\qquad |\nabla z|^2\le q(1-z^2).
\]
The last pair follows from \(\nabla H=A x^\top\) and \(\nabla z=A e^\top\). The angle of a normal to the mirror is superharmonic on its positive side, since
\((1-z^2)(\arcsin z)''=z(\arcsin z)'\).
The same sign holds for every odd Taylor truncation, avoiding singularities at the poles. Use
\[
 f(z)=\sum_{\ell=0}^5 c_\ell z^{2\ell+1},\qquad
 (c_0,\ldots,c_5)=(1,1/6,3/40,5/112,35/1152,63/2816).
\]
For \(z\ge0\), \(f''\ge0\), so \( -q z f'(z)\le D f(z)\le0\) by telescoping; for \(z\le0\) the inequalities reverse.

Put \(p=P/m,\ M(s)=\sum_{i\ge0}s^{2i}/(2i+1)!!\). For smooth odd \(a,h\), the S63 identity and self-adjointness give
\[
 0= E\big[B(s,z)-h(s)D f(z)\big],
\quad B=1+sa-a'+a'z^2-(ba+p s M(s))z
       + f(z)\,[h''(1-z^2)-h'(s-bz)].                                    \tag{70.1}
\]
Indeed the ambient Gaussian divergence of \(s M(s)e\) is 1 and \(E[z s M(s)]=m/P\). By symmetry consider \(s\ge0\). We use \(h(s)\ge0\); for \(z\ge0\) it is enough to make \(B>0\) away from \((0,0)\). For a mirror direction \(sz\ge0\) by the supporting inequality applied to the reflected point (and \(z=0\) at a fixed point).

### Explicit scalar inequalities

Write \(t=s/R,\ x=t^2\) for the rest of this calculation. Set
\[
 a=s\left(1+\sum_{i=1}^9 A_i x^i\right),\qquad
 h=\sum_{j=1}^5 H_j(t^{2j+1}-t^{13}).
\]
Primes in (70.1) always denote derivatives with respect to \(s\). The rows in table order, multiplied by \(10^6\), are

~~~text
       A1      A2       A3        A4         A5        A6         A7        A8       A9      | H1      H2       H3       H4       H5
   344063  114234   698720   -584758   -2761732   7168415   -9992597   7580617 -2231417    | 7403   -7403   219934  -127561  -292802
   318422  259751  -206464   1291628   -4650424   8098545   -9998088   7285145 -2091967    | 1912   74958   -78657   285998  -542252
   289998  842933 -4277827  12083998  -20287192  23330237  -21268316  12614082 -3078133    | 1488  340630 -1223884  2232780 -2059618
   271063  953840 -4840641  12488929  -18649409  19229688  -17243274  10644563 -2647253    |  218  414951 -1479160  2585899 -2290918
~~~

First, on \(0\le t\le1\),
\[
 a\ge s,\quad a'\ge.84,\quad 1+sa-a'\ge.98t^2,\quad
 0\le h\le.024t,\quad |h'|\le.16t^2,\quad h''\le.24t.                   \tag{70.2}
\]
For clarity, elementary coefficient details are given below. For \(z\ge0\) the coefficient of \(b\) in \(B\) is nonpositive by (70.2), since \(f(1)<1.34\). Also \(p\le .78025\) by monotonicity of \(r/(\exp(r^2/2)-1)\) and \(r_2(.65)<1.449015\). By S63, on \([.759,.77]\), \(p\) is at most the chord from \((.759,.78025)\) to \((.77,.77124)\): the decreasing convex \(p_0(b)=R_2(b)/(\exp(R_2(b)^2/2)-1)\), \(R_2-1/R_2=b\), is at most .78016 and .77124 at those endpoints respectively. The endpoint estimates use the positive exponential series through degree 12 and the next term times 2 for the tail. By affinity, the only test points \((b,p)\) needed are the first three upper endpoints and .759 with \(p=.78025\), then \((.77,.77124)\) for the same fourth row. Replace \(M\) by
\[
 M_*(s)=\sum_{i=0}^7 s^{2i}/(2i+1)!!+(6/5)s^{16}/17!! .
\]
This bounds it from above since \(1.55^2/19<1/6\); write \(B_*\) for the resulting lower test.

To check \(B_*>0\), use the two triangles of the unit square:
\[
 P_+(x,v)= B_*(R t,tv)/t^2,\quad x=t^2,\qquad
 P_-(y,w)= B_*(R z w,z)/z^2,\quad y=z^2 .
\]
Here both polynomial arguments belong to \([0,1]\); the sign label does not refer to negative \(z\). Every monomial \(x^i v^j\) in \(P_+\) becomes \(y^i w^{2i+2-j}\) in \(P_-\). The minimum coefficients in the binomial basis exceed the following lower bounds. Split the first argument at \(1/2\) in both polynomials. Split the second argument at .94 in \(P_+\) only; the first and second columns refer to those two intervals. Use bidegrees \((11,13)\) and \((11,21)\), respectively.

| \(R,b\) | \(P_+,v\le.94\) | \(P_+,v\ge.94\) | \(P_-\) |
|---|---:|---:|---:|
| 1.55, .73  | .00740 | .00740 | .00740 |
| 1.51, .74  | .00191 | .00191 | .00191 |
| 1.46, .75  | .00149 | .00148 | .00148 |
| 1.42, .759 | .00021 | .00021 | .00035 |
| 1.42, .77  | .00070 | .00021 | .00021 |

Here are direct summation instructions for these rational details; no numerical optimization premise is needed. For each power \(X^j\) on an interval \([l,r]\), its coefficient at index \(i\) and degree \(d\) is
\[
 C(j;i,d,l,r)=\frac{\sum_{a=0}^j\binom ia\binom{d-i}{j-a}r^a l^{j-a}}{\binom dj}
\]
by the binomial theorem. Use the product for two powers. The expansion of \(P_+\) starts with \(R^2+v^2-Rv(b+p M_*(R\sqrt{x}))\). Add
\[
 \sum_{i=1}^9 A_i\{x^i[R^2-bRv+(2i+1)v^2]-(2i+1)x^{i-1}\}
 +\sum_{j=1}^5 H_j(T_j-T_6)
\]
where, writing \(n=2j+1\),
\[
 T_j=\sum_{\ell=0}^5 c_\ell v^{2\ell+1} x^{j+\ell-1}
    [n(n-1)(1-xv^2)/R^2-nx(1-bv/R)] .
\]
For (70.2), use \(C\) at degree 11 on the two halves in \(x\). The coefficients of \(a/s,a',(1+sa-a')/t^2\) are at least \(1,.843,.982\); those of \(h/t,\ \pm h'/t^2,\ h''/t\) are at most \(.0237,.159,.235\). The coefficients of \(h/(t^3(1-x))=\sum H_j\sum_{l=j-1}^4 x^l\) at degree 8 on the full unit interval are at least .000218. These give (70.2) with room.

### Arbitrary directions in rank three

In rank three G69 gives \(q\le H^2\le(4.6-.707)^2<15.2\). For \(s\ge0,z<0\) simply keep the favorable \(ba|z|\) and discard \(psM(s)|z|\). Using (70.2), \(f(1)<1.34,\ f'(1)<2.71\), we have
\[
 B-hD f\ \ge\ .98t^2+.84z^2+.707(1.42)t|z|
 -[1.34(.24+.16(1.55+.77))+.024(15.2)(2.71)]\,t|z|>0
\]
by the elementary quadratic inequality. Thus in all stated cases the integrand in (70.1) is nonnegative, strictly positive away from the zero pair, contradicting its zero mean. This proves the four bounds.

Independent replay: all five boundary pairs in the displayed pressure tests, all fifteen triangle sign groups, and all one-variable h and a bounds were reproduced in exact rational arithmetic.
