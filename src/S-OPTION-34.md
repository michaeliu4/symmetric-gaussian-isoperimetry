# S-OPTION-34. Take the determinant before separating the radius coefficients

This is an optional shorter ending to T268, **not** an extra assumption or a larger pressure range. Keep the five T268 rows exactly, the spectral and two-square derivation through the moving quadratic, and the hypothesis of G293 in force. The last degree-20 check can be dropped as follows.

Use R262-odd-gap notation, with the possibly sloped T268 \(V_2\) in the cubic square. Write
\[
 A=a_0-H^2 V_2^2 a_3,\quad B'=a_1+(V_2^2+2H^2V_2)a_3,\quad
 C'=a_2-(2V_2+H^2)a_3,\qquad M=A_1F^2.
\]
We need the quadratic \(A+B't+C't^2\) positive. For \(0\le k\le1\), \(F\ge1,\ Z_0=1+r-2rk-(1-r)k^2\in[0,1+r]\), hence \(A_0\ge(1+r)(1-r^2)>0\), \(M>0\). Keep all three entries at the **same** k. The sign of the smaller eigenvalue cannot change without a zero of the determinant. At \(k=0\), \(MC'>.61\) for all five rows.

Here is the entire remaining scalar comparison. Set \(k=v/(1+v)\) and
\[
 (U,V,W)=(1+v)^6 M(A,B',C').
\]
These are polynomials. In each of the five rows the coefficients in increasing powers of v of \(4UW-V^2\) are strictly larger than
\[
 (.01,\ 2,\ 17,\ 41,\ 25,\ -19,\ 13,\ 113,\ 68,\ 42,\ 26,\ 4,\ .22).
\]
For reproducibility, take \(P=MA, MB', MC'\) respectively and use the seven sums
\(\sum_{j=0}^i [k^j]P\binom{6-j}{i-j}\) for their coefficients. Convolve as \(\sum_{i+j=l}(4U_i W_j-V_iV_j)\). The smallest entries for powers 8 and 9 come from \(d_{\max}=87\) (greater than \(68.78,42.52\)); all others come from \(d_{\max}=33\) (including \(25.9056\ldots,-18.5188\ldots,13.6862\ldots\) for powers 4–6). This uses only rational multiplications, with \(V_2(k)\) substituted **before** expansion; the reciprocal square still uses \(V_1\).

The sole negative coefficient is absorbed by its neighbors since \(25-19v+13v^2>0\) on the entire real line. Thus the determinant is strictly positive throughout, including \(k=1\) by the leading coefficient. This proves the quadratic estimate for all real t without separating the common radius parameter of its entries. No other T268 comparison or downstream gap hypothesis is changed.
