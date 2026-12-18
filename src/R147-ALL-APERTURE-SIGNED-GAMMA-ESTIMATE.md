# R147. An all-aperture signed gamma estimate

> **Normalization correction.** The transfer from the normalized kernel to S98g (g.4) loses a factor of \(R\) in the signed \(b^2\) term. The original record is preserved below. Its normalized interpolation work may still apply, but its displayed absolute bound must be corrected before use. [Erratum](ERRATUM-SIGNED-NORMAL-PRESSURE-KERNEL.md).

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

**Internal review.** The coordinator checked the negative-half derivative and finite root intervals, the positive-half extension and tilt correction, and independently reran the exact table audit. This weaker all-aperture kernel is separate from any stability-supported half exclusion.
