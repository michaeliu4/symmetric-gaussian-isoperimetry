> **Historical formulas.** Use the amended normalization and small-parameter bounds in [R153](R153-SIGNED-GAMMA-NORMALIZATION-REPAIR.md). The older unnormalized coefficient and small-parameter column below are not valid as originally printed.

# R146. A direct interpolation gap for the signed gamma comparison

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
## R147. An all-aperture signed gamma estimate

Extend the notation of R146 to **every** \(0<a\le1\), still \(0<b\le.065\) (and by continuity also \(b=0\)). The normalized saving in (146.1) is at least .405. Hence S98g (g.4) holds on this entire range with
\[
 A_0=.501\sqrt2/R^3-.9967/R,\quad B_0=x^{12}R^{-4}(.669-.987\sqrt2/R),\quad
 D_0=\sqrt2 x^{16}R^{-5}(.087-.405/R^2).
\]
The aperture here refers only to the **kernel**, not to the Codazzi or scalar tangent steps.

1. Retain \(T=1/z\ge1,\ p=1/H\in[1,2]\) in the negative half-line estimate; \(\phi,Q\) denote the standard Gaussian density and upper tail. Discard the binomial correction, but use the exact cutoff \(T\), obtaining
\[
 A_p(T)=.942\bigg(\int_0^T\min(v^6/18,pv^2)\phi(v)\,dv+pT^2Q(T)\bigg)
 \ \ge\ .050+.101p .
\]
For the second inequality it suffices to check p=1,2 by concavity. Above \(T_p=(18p)^{1/4}\) the derivative is positive. Below that point it equals \(.942\,T\phi(T)B_p(T)\), where \(B_p(t)=t^5/18-pt+2pQ(t)/\phi(t)\) is strictly convex, since \(Q(t)/\phi(t)=\int_0^\infty e^{-tw-w^2/2}dw\). Thus only \(t=1\) and the larger root of B need checking.

| p | \(A_p(1)>\) | \(l,m,r\) | \(B_p(l),B_p(m),B_p(r)\) within .0001 | \(A_p(m)>\) |
|---:|---:|:---|:---|---:|
| 1 | .15148 | 1.60,1.65,1.70 | −.02938,−.00305,.03652 | .16242 |
| 2 | .30093 | 2.16,2.18,2.20 | −.11782,−.04587,.03084 | .25259 |

These brackets use R146's truncated moment formulas and Taylor orders 49,50 for the exponential. In each row B increases on \([m,r]\) by convexity, and \(t\phi(t)<1/4\), so the losses from \(A_p(m)\) are at most \(.04(.05)/4,\ .046(.02)/4\) respectively.

2. In the positive half-line estimate extend the Taylor sum (146.3) through \(k=10\); for \(k=9,10\) the two central moment bounds are \(>.489,\ <-.021\) by the same recurrence. In R146 §3 replace degree 8 by 10. Round \(v_k,\sqrt{1-L}\) up to multiples of .0001 (in every occurrence); round \(m_1\) and \(\sqrt\pi\) down to .39894 and 1.7724; use the degree-three Taylor lower bound for the exponential in \(U_k\). Round the resulting \(c_j\) down to multiples of .0001 **after** collecting coefficients. The minimum of the degree-12 Bernstein coefficients of \(y^2\sum c_jt^j\) in each row is as follows, with \(H=\max(.5,H_1)\) as before.

| L | \(H_1\) | Z | lower bound |
|---:|---:|---:|---:|
| 0 | .25 | .5 | .1908 |
| .25 | .5 | .708 | .1793 |
| .5 | .65 | .807 | .2015 |
| .65 | .75 | .867 | .2237 |
| .75 | .85 | .922 | .2419 |
| .85 | .925 | .962 | .2705 |
| .925 | 1 | 1 | .2973 |

Adding \(.050+.101/H\) in each case gives \(>.4068\).

3. Now \(u=cz\le .0325\), since \(z\le\sqrt h,\ c=b\sqrt{1-h}\). Use the §4 calculation with \(e^E\le(1+.087z^2)(1+.501c^2)\), so
\[
 J_z(c)\le1+.087z^2+.501c^2-u+u(1.044u-.967E)
       \le1+.087z^2+.501c^2-.987u
\]
by maximizing the last bracket in z. In the signed part, \(3(1+.0325)c^2/4<.0033\), so \(S_z(c)/r_0\le .669z-.9967c\) still holds. Combining these two inequalities with the normalized saving proves the assertion.

## R148. A stronger signed gamma estimate up to h=5/8

With R147's assumptions, **for every \(a\le1,\ h\le5/8\)** the normalized saving in (146.1) is at least .53. One may replace .405 by .53 in R147's \(D_0\) in this range, and by .55 for \(.4\le h\le.55\).

**Positive half.** In the Jensen estimate of (146.3), write \(s=zw\). For t on \([0,1]\) with density \(3t^2\), mean \(\mu=3/4\), use
\[
 E\frac1{1+st}=\frac1{1+s\mu}
       +\frac{s^2}{(1+s\mu)^2}E\frac{(t-\mu)^2}{1+st}.
\]
The tilted probability proportional to \((t-\mu)^2\) has mean \(7/12\), and the variance before tilting is \(3/80\). Hence Jensen bounds D below by its former lower bound times
\[
 1+\frac{3s^2}{80(1+3s/4)(1+7s/12)}.
\]
Using \((1+x)^k\ge1+kx\), the additional integral for each k can be estimated by Jensen over \(w^{3k+2}N/m_{3k+2}\): the tilt times the reciprocal powers in w is decreasing convex, and the mean of w is at most \(v'=\sqrt{3k+3}\). In R147 §2 this adds to \(c_k\), after its earlier rounding,
\[
 \frac{3k\,m_{3k+2} U'_k(1+L+\cdots+L^{k-2}) Z^k}
      {80\cdot 3^k k!(1+3v' Z/4)^{k+1}(1+7v'Z/12)}
\]
with \(U'_k\) defined using \(v'\) instead of \(v_k\). Under the same projective substitution the product of the last two denominators, multiplied by \(y^{k+2}\), is
\[
 [D_*+(3v'/4-1.98)Zt]^{k+1}[D_*+(7v'/12-1.98)Zt].
\]
Its maximum is at \(t=1\). For \(k\ge3\) both slopes are positive. For \(k=2\) the log is concave and its derivative at 1 is positive since \(3(.27)/(1+2.25Z)>.23/(1+1.75Z)\). Thus there is no loss of a y factor. Use the same outward rounding rule for \(v',U'_k\), bound \(m_{3k+2}\) as in R146 by its lower radical bound, and round the final coefficients down to multiples of .00001.

**Negative half.** For \(x=zv\le1\), use the stronger estimate
\[
 D\ge v^2[-\tfrac12\log(1-x)-x/6],
 \qquad r=\alpha v^2 .
\]
Indeed \(1/(j+2)\ge1/(2j)\) for \(j\ge2\). On \(r\le2/3\), the series of \(1-e^{rx/2}(1-x)^{3r/2}\) has nonnegative coefficients: beyond its constant part the product of \(e^{rx/2}\) with \(1-3rx/2\) has negative coefficients, and the other binomial terms of \((1-x)^{3r/2}\) are nonpositive. Retain the first three powers before squaring in (146.2); this improves the correction in R146 §1 to
\[
 \frac{v^6}{18}\{(3/2-r)x+(25/16-9r/4+7r^2/12)x^2\}.                 \tag{148.1}
\]

**Smaller z.** Put \(Z_0=\min(.53,Z)\). On \(0<z\le Z_0\) use R146 with \(Z_0\) instead of Z, using (148.1) up to \(v_1=\min(1/Z_0,\sqrt{2/(3\alpha)})\), and the old correction beyond. Thus add to B,C respectively
\[
 .942 I_7(v_1)/36,\qquad
 \frac{.942}{18}\left[(25/16-11/12)I_8(v_1)-\tfrac34\alpha I_{10}(v_1)\right],
 \quad I_j(t)=\int_0^t v^j\phi(v)dv.
\]
The R146 polynomial test now has degree 14, applied to the combined bound without subtracting .56.

**Larger z.** On \(.53\le z\le Z\), \(T=1/z\le1/.53\) so \(\alpha T^2\le2/3\). The negative half contributes at least \(N(T)-.0015\), where
\[
 N(T)= I_6(T)/18+pT^2 Q(T)
   +\frac{.942}{18T}(\tfrac32 I_7(T)-\alpha I_9(T))
   +\frac{.942}{18T^2}(\tfrac{25}{16}I_8(T)-\tfrac94\alpha I_{10}(T)
                       +\tfrac7{12}\alpha^2 I_{12}(T)).
\]
Indeed on the baseline terms alone use
\((1-\lambda)e^{cv}\ge1-.058(1-v/V)_+\), \(V=1.55\), from \(1-\lambda\ge.942,\ .942\sqrt{3/8}V>\sqrt\pi/2\).
Since \(T\ge1.26,\ \phi(1.26)<.182,\ T(V-T)_+\) is nonincreasing there, the baseline loss is at most
\[
 .058\left[\frac{.4V^7}{18\cdot56}+
 \frac{1.26^2\cdot .182(V-1.26)^2}V\right]<.0015 .
\]
This proves the claimed bound by (148.1).

**Arithmetic.** The small-z column is the minimum (rounded down) of the degree-14 Bernstein coefficients just described. The large-z columns give the separate lower bounds for \(y^2\sum c_j t^j\) (degree 12 as in R147) and \(N(T)\) before subtracting .0015.

| L | \(H_1\) | Z | small z | large z, positive | large z, N |
|---:|---:|---:|---:|---:|---:|
| 0 | .25 | .5 | .5349 | — | — |
| .25 | .5 | .708 | .5364 | .1915 | .3598 |
| .4 | .5 | .708 | .5632 | .2165 | .3598 |
| .5 | .55 | .742 | .5740 | .2303 | .3285 |
| .55 | .60 | .775 | .5762 | .2358 | .3008 |
| .60 | .625 | .791 | .5848 | .2454 | .2882 |

For the last column expand \(Q(T)=1/2-I_0(T)\) and use the R146 lower and upper moment polynomials of Taylor orders 9 and 10, respectively. Each truncated integral is positive throughout this range (the odd Taylor lower exponential is positive on \([0,1/(2\cdot.53^2)]\)). Use the R146 radical bounds on all coefficients. The resulting expression is a polynomial of degree at most 31: its degree-31 Bernstein coefficients on \([1/Z,1/.53]\) are obtained by replacing each \(T^k\) by
\[
 \binom{31}k^{-1}\sum_{j=0}^k\binom ij\binom{31-i}{k-j}
                     (.53)^{-j} Z^{-(k-j)},\quad 0\le i\le31.
\]
For the small-z column \(v_1\) can be rounded down with the R146 radical rule, since the **increment** over the old integrand is nonnegative on this interval. The entire conclusion follows by finite, displayed polynomial signs. An optional exact rational replay of these coefficients is included with R147. This gives only the sharpened interpolation kernel step, not a perimeter theorem.