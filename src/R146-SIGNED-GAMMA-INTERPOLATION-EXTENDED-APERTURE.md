# R146. A direct interpolation gap for the signed gamma comparison

> **Normalization correction.** The transfer from the normalized kernel to S98g (g.4) loses a factor of \(R\) in the signed \(b^2\) term. The original record is preserved below. Its normalized interpolation work may still apply, but its displayed absolute bound must be corrected before use. [Erratum](ERRATUM-SIGNED-NORMAL-PRESSURE-KERNEL.md).

Use the notation of Stability S98g. This section is a **scalar** result only, independent of any principal curvature classification. Write \(d\ell=dw/\sqrt{2\pi},\ N=e^{-w^2/2},\ G_z=(1+zw)_+^{1/z^2}e^{-w/z}\), and
\[
 h\in(0,1),\quad 0<a\le\tfrac12,\quad z=a\sqrt h,\quad
 0\le b\le .065,\quad c=b\sqrt{1-h},\quad \lambda=\sqrt\pi b/2 .
\]
Then
\[
 \int(1+\lambda\,\operatorname{sgn}w)e^{-cw}
          [(1-h)N+hG_z-N^{1-h}G_z^h]\,d\ell
                \ \ge\ .56\,h(1-h)z^2 .                               \tag{146.1}
\]
In particular the kernel estimate S98g (g.4) holds throughout \(a\le1/2\) if in \(D_0\) one uses \(.08425-.56/R^2\) in place of \(.084-.565/R^2\). One may also put .501 instead of .503 in \(A_0\). The Codazzi and scalar-tangent steps beyond the kernel are separate.

## 1. Negative half-line: comparing the logarithm to a power

Normalize the gap by \(h(1-h)z^2\) throughout. On \(w=-v<0\), set \(D=\log(N/G_z)\) where \(zv<1\), and \(D=+\infty\) otherwise. The normalized gap before the tilt is \(N F_h(D)/z^2\), where
\[
 F_h(D)=\frac{(1-h)+he^{-D}-e^{-hD}}{h(1-h)} .
\]
For fixed \(D\ge0\), it decreases in h: it is the second divided difference of the exponential at \(0,h,1\), hence the integral of \(D^2 e^{-D(ht+s)}\) on \(t,s\ge0,\ t+s\le1\), also immediate by direct integration. For \(1/2\le H<1\),
\[
 F_H(D)\ge H^{-1}(1-e^{-\sqrt{H/2}D})^2.                               \tag{146.2}
\]
Indeed for \(p=\sqrt{H/2},\ H>1/2\), multiply the difference by \(H(1-H)\). The result
\(H e^{-D}-e^{-HD}+2(1-H)e^{-pD}-(1-H)e^{-2pD}\)
has a triple zero at 0 and is positive for large D since \(p<H<1<2p\). No other zero is possible: a nonzero sum of four exponentials with distinct real exponents has at most three real zeros counted with multiplicity, by factoring off one exponential and using Rolle inductively. Equality holds at \(H=1/2\). The bound extends to \(H=1\) by passage to the limit.

For \(0<zv<1\), the series of the logarithm gives
\[
 D=v^2\sum_{j\ge1}(zv)^j/(j+2)
          \ge -(v^2/3)\log(1-zv).
\]
Fix upper bounds \(H\ge\max(h,1/2),\ Z\ge z\), put \(\alpha=\sqrt{H/2}/3\), \(v_0=\min(1/Z,1/\sqrt\alpha)\). Then
\[
 F_h(D)/z^2\ge \min(v^6/18,\ v^2/H,\ 1/(H Z^2))
      +\mathbf1_{v\le v_0}\frac{v^6}{18}
       \left[(1-\alpha v^2)zv+
          \frac{(1-\alpha v^2)(11-7\alpha v^2)}{12}(zv)^2\right].
\]
For \(zv<1\) use \(1-(1-zv)^{\alpha v^2}\ge zv\min(\alpha v^2,1)\). On \(v\le v_0\) square the first three nonnegative binomial terms, retaining powers through four. For \(zv\ge1\) simply use \(F_h(+\infty)=1/h\). The negative-side weight is at least .942. Thus this half contributes at least
\(A+B z+C z^2\), where \(A,B,C\) are lower bounds for the integrals of the three coefficients against \(.942\,N(v)d\ell(v)\) on \(v\ge0\).

## 2. Positive half-line: a finite Taylor lower bound

Here \(D=\log(G_z/N)\) satisfies
\[
 D=z\int_0^w \frac{t^2}{1+zt}\,dt
    \ge \frac{z w^3}{3(1+3zw/4)}
\]
by Jensen. All terms of
\(((1-h)+h e^D-e^{hD})/[h(1-h)]\)
starting with degree two are nonnegative. Write \(m_j=\int_0^\infty w^j N(w)\,d\ell(w)\). For each \(2\le k\le8\) put \(v_k=\sqrt{3k+1}\), \(d_k=3v_k/4\), and use the probability with density \(w^{3k}N/m_{3k}\) on this half-line. Its second moment around \(v_k\) is at least .48 and its third moment around \(v_k\) is negative. Explicitly these are
\[
 2v_k(v_k-\bar w),\qquad (4v_k^2+1)\bar w-4v_k^3,\qquad
 \bar w=m_{3k+1}/m_{3k},
\]
respectively; substitution of \(m_0=1/2,\ m_1=1/\sqrt{2\pi},\ m_{j+2}=(j+1)m_j\) gives a lower bound .489 and upper bound \(-.023\) respectively in these seven cases.

The function \(e^{-cw}(1+3zw/4)^{-k}\) has derivatives with alternating signs, so its Taylor polynomial at \(v_k\) through degree three is a lower bound on the positive half-line. Integrate this polynomial. The linear and cubic contributions are positive. Using the linear and quadratic contributions (dropping c in their derivative factors) gives a lower bound by its value at \(v_k\) times
\[
         1+.24[k p/v_k+k(k+1)p^2],\qquad p=\frac{3z/4}{1+d_k z}.
\]
Suppose \(h\ge L\). By concavity of the log of the tilt as a function of b,
\[
 e^{-cv_k}(1+\lambda)
  \ge U_k:=\min(1,(1+.065\sqrt\pi/2)\exp[-.065 v_k\sqrt{1-L}]).
\]
Consequently the normalized positive half contributes at least
\[
 \sum_{k=2}^{8}
 \frac{m_{3k}U_k(1+L+\cdots+L^{k-2})z^{k-2}}
      {3^k k! (1+d_k z)^k}
     \left[1+.24\left(kp/v_k+k(k+1)p^2\right)\right].                \tag{146.3}
\]

## 3. Fixed polynomial signs for the combined bound

Put \(D_*=1+1.98Z,\ t=zD_*/[Z(1+1.98z)]\in[0,1]\) and \(y=D_*-(D_*-1)t\). Thus \(z=Zt/y\). As \(d_k\ge1.98\),
\[
             (1+d_k z)^{-1}\ge y/(1+d_k Z).
\]
So (146.3) dominates \(y^2\sum_{j=0}^8 c_j t^j\), where the \(c_j\) are coefficientwise lower bounds for
\[
 \sum_{k=2}^{8}\frac{m_{3k}U_k(1+L+\cdots+L^{k-2})Z^{k-2}t^{k-2}}
      {3^k k! (1+d_k Z)^k}
     \left[1+.24\left(kp_*t/v_k+k(k+1)p_*^2t^2\right)\right],\qquad
             p_*=\frac{3Z/4}{1+d_k Z}.
\]
The following small table gives suitable rational lower bounds. Each row covers **all** \(h\in[L,H_1]\), taking \(H=\max(H_1,.5)\) and \(Z\ge\sqrt{H_1}/2\). Values A,B,C are multiplied by 1000 and the nine \(c_j\) by 10000.

| L | H₁ | Z | 1000(A,B,C) | 10000(c₀,…,c₈) | lower sign |
|---:|---:|---:|:---|:---|---:|
| 0 | .25 | .25 | 285,106,109 | 1657,541,228,93,41,18,9,1,0 | .017 |
| .25 | .5 | .354 | 277,106,109 | 1309,631,324,162,83,44,24,5,3 | .026 |
| .5 | .65 | .404 | 239,77,74 | 1202,734,430,243,137,78,45,11,6 | .010 |
| .65 | .75 | .434 | 217,64,60 | 1149,795,508,310,187,113,69,18,11 | .012 |
| .75 | .85 | .461 | 197,55,49 | 1102,829,566,367,234,149,94,25,16 | .009 |
| .85 | .925 | .481 | 183,49,43 | 1079,873,633,435,293,195,130,35,23 | .021 |
| .925 | 1 | .5 | 171,43,37 | 1049,907,689,496,349,243,169,46,31 | .028 |

For reproducibility, the three negative-side integrals require only powers of v against the Gaussian density. For A break the minimum at \(1/\sqrt\alpha,1/Z\) in that order if \(1/\sqrt\alpha\le1/Z\); otherwise at \((18/(H Z^2))^{1/6}\) directly from sixth power to constant. For B,C the upper endpoint is \(v_0\). Truncated moments at t are bounded by consecutive alternating Taylor sums
\[
 \frac{1}{\sqrt{2\pi}}\sum_{j=0}^{J}
       \frac{(-1)^j t^{k+1+2j}}{2^j j!(k+1+2j)}
\]
for \(J=49,50\); tails by subtraction from \(m_k\). For positive coefficients use Taylor orders 11 and 12 for the exponential in \(U_k\). Radicals may be bracketed outward at \(10^{-12}\) by powering, with \(3.14159265358979<\pi<3.14159265358980\).

The last column is a lower bound for every degree-12 Bernstein coefficient of
\[
          y^4\sum c_j t^j+(A-.56)y^2+B Z t y+C Z^2 t^2 .
\]
For direct rational verification replace each monomial \(y^p t^q\) in that expression by
\[
 \sum_{j=0}^p \binom pj D_*^{p-j}
        \binom{12-p-q}{i-q-j}/\binom{12}i,\qquad 0\le i\le12,
\]
with out-of-range binomials zero. This proves the signs by fixed polynomial arithmetic, not numerical integration over the h,z domain. Division by \(y^2\) proves (146.1).

## 4. The endpoint tilts

For \(J_z(c)=\int G_z e^{-cw}d\ell\) the same gamma integral and upper Stirling bound as S98g give
\(J_z(c)\le \exp(E-u+u^2/2)\) with \(E=z^2/12+c^2/2,\ u=cz\le.01625\). On \(0\le z\le.5,\ 0\le c\le.065\) we have
\[
 e^E\le(1+.08425 z^2)(1+.501 c^2),\quad
 e^{-u+u^2/2}\le1-u+u^2.
\]
Hence
\[
 J_z(c)\le1+.08425z^2+.501c^2-u+u(1.043u-.983 E)
             \le1+.08425z^2+.501c^2-.988u .
\]
At fixed c the bracket is bounded by \((3(1.043)^2/.983-.4915)c^2<.012\). For \(S_z(c)\) the gamma mode calculation in S98g did not require a z cutoff. To keep track of the denominator in the quotient ODE explicitly, divide by \(r_0=\sqrt{2/\pi}\). Then
\[
 \frac{S_z(c)}{r_0}\le\frac{2z}3\,\frac{J_z(c)}{J_z(0)}
        -\int_0^c\frac{J_z(c)}{(1+zt)J_z(t)}\,dt.
\]
Here \(J_z(c)/J_z(0)\le\exp(c^2/2-zc/(1+zc))\) by integrating the logarithmic derivative, and \(J_z(c)/J_z(t)\ge 1-z(c-t)\), so the integral is at least \(c(1-cz)\). Using \(e^{-s}\le1-s/2\) for \(s=zc/(1+zc)\) bounds the right side by
\[
 .669z-c+c^2z-\frac{c z^2}{3(1+zc)}
        \le .669z-.9967c
\]
since \(cz-z^2/(3(1+.01625))\le3(1+.01625)c^2/4<.0033\). This replaces the earlier insufficiently justified \(c(1-cz/2)\) estimate and suffices for the stated kernel.
The Gaussian endpoints obey the same bounds at zero z. Combining with (146.1) as in S98g proves the kernel assertion. No global claim is made about the rest of S98g at this larger aperture.

**Internal review.** Stability and the coordinator checked the signed gamma interpolation, exact change of variable and endpoint normalization after correcting the quotient estimate. The coordinator built and reran [a separate rational, directed replay](R146-independent-gamma-table-check.py) of all seven truncated-moment and Bernstein tables. No half-volume result outside the separately proved curvature conditions is claimed.
