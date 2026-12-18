# V197. Retain the polar metric of the frame in the two-column square

Assume S98zzzb §§1–2 and V196, with
\[
 \epsilon S\le.188,\quad \epsilon S=(20+B)b^2/B^2-1,
 \quad ab\ge.0545,\qquad E|\nabla H_0|^2\ge1.525 E|H_0|^2 .
\]
Use the global test \((\alpha,\beta,\sigma,\rho)=(.85,.17,.90,.17)\),
\(\eta=\min(\omega L_+^5,L_+),\ \omega=(8/9)^4\) and centering charge \(.033 L^2\).
We prove its lower sign on
\[
 \{L\le9/8,\ p\le.82\}\ \cup\
 \{L\le-.28,\ p\le.91\}\ \cup\
 \{.38\le L\le9/8,\ p\le1.015\}\ \cup\
 \{.5\le L\le9/8\}.
\]
These statements concern the 16/17 contact, effective dimension 21, and are not by themselves an exclusion.

## 1. The coupled Schur estimate

In V193 §2 denote the local scalar \((1-V)\sigma\) by k, keeping K for the actual ambient frame. Use the V196 norm costs \(2.70,2.28,1.39,1.24\) respectively, including \(2(1.39)\) in P. Keep the polar metric in S98zzzb's second completed square:
\[
 d\,|kp^3K^{-\top}\mathcal W-phK X_*|^2
 =d\left[k^2p^6\langle Q^{-1}\mathcal W,\mathcal W\rangle
 +p^2h^2\langle Q X_*,X_*\rangle-2kp^4 h \mathcal W\cdot X_*\right],
 \qquad Q=K^\top K .
\]
The mixed term is unchanged. Thus for each eigenvalue \(\gamma\) of Q the cost in the coefficient A uses \(1/\gamma\), while the cost in the constant coefficient uses \(\gamma\). They cannot both be worst. The eigenvectors need not be tangent: express both tangent vectors in the full ambient orthonormal basis.

Write \(X_*=\sqrt D\,n\), n unit (arbitrary for \(D=0\)). Let \(W_i,n_i\) be the coordinates of \(\mathcal W,n\). The lower form is bounded by
\[
 \sum_i [A(\gamma_i)W_i^2 + E(\gamma_i)n_i^2 - Z |W_i n_i|]-P|\mathcal W|,
\]
using an upper bound \(Z\ge |C|\sqrt D\), with P an upper bound too. For the eigenvalue range \([2.28^{-2},2.70^2]\), take endpoint lower bounds \((A,E+e_1)\) on the left and \((A+a_1,E)\) on the right, \(a_1,e_1\ge0\). At fixed coordinates the exact expression is concave in \(\gamma\), so endpoint inequalities suffice.

Put \(G=P+Z,\ H=4AE-G^2\). The ordinary check \(A>0,\ H>0\) works as before. Otherwise, for \(A,Z>0\), use
\[
 H+\min\left\{4Ae_1,\ \frac{Z G^2a_1}{AZ+G a_1}\right\}>0.
\]
Indeed take \(m=AP/G\), pay \(P|\mathcal W|\) by \(m|\mathcal W|^2+P^2/(4m)\) with zero price if \(P=0\). Allocate the constant against \(\sum n_i^2=1\). The two endpoint conditions after minimizing over each \(W_i\) are
\(E(\gamma)-P^2/(4m)-Z^2/[4(A(\gamma)-m)]>0\).
Multiplication by \(4A\) gives the claimed test, including when P is zero.

## 2. Bounds accompanying the sign

Use the V195 interval protocol with ratio cuts \(1.056,1.067,1.078,1.096,1.122,1.166\).
Replace \((.0577,.156,19)\) in the bounds on \(\epsilon,\epsilon S\) by \((.05636,.188,20)\). Now
\(p^4D/r^6\le(4/27)(2.313/(1+1.125/4)^2)^3<.42\)
as in V195. The denominators in c,d use \(.17-.42j_0\) and
\(.26575+.0545/j-.01606/j_0\), respectively, where j denotes the upper support endpoint; retain also V195's local lower bound for R. As always the two replacements are made before expanding squares. The new T is \(L-\omega L_+^5\), bounded above by \(\min(.602,u-\omega l_+^5)\) since \(.8(9/8)/5^{1/4}<.602\). Multiply V193's entire taper Q term by \(\omega\). Use .90 instead of .88 also in v. All other expressions, including the signed cross coefficient, are as in V193 with the stated new costs.

For clarity, the base \(A,E\) are the familiar separate endpoint estimates. Evaluate the A bound also with \(2.70^{-2}\) instead of \(2.28^2\) to obtain \(A+a_1\). Evaluate the E bound with \(2.28^{-2}\) instead of \(2.70^2\) in its coefficient of D and **then** minimize the changed coefficient times D over the two D endpoints to obtain \(E+e_1\). In the sidecar A1 denotes \(a_1\); E1 denotes \(4Ae_1\).

Take these rows in every ratio band:
\[
\begin{array}{rrrr|rrr}
 l&u&i&j&U&V&j_0\\\hline
-1.096&1.125&.304&.74&1&0&.25\\
-1.096&1.125&.74&.82&.4&0&.25\\
-1.096&-.28&.82&.853&.18&0&.25\\
.38&1.125&.82&.978&.56&0&.25\\
-1.096&-.28&.853&.872&.089&0&.27\\
-1.096&-.28&.872&.91&.034&0&.36\\
.38&1.125&.978&1.015&.25&0&.15\\
.5&1.125&1.015&1.038&.16&0&.14\\
.5&1.125&1.038&1.065&.12&0&.15\\
.5&.83&1.065&1.152&.06&0&.185\\
.83&1.125&1.065&1.152&.32&.05&.2\\
.5&.78&1.152&1.19&.05&.073&.18\\
.78&.82&1.152&1.19&.25&.14&.18\\
.82&1.125&1.152&1.228&.5&.25&.22\\
.5&.82&1.19&1.228&.17&.173&.215\\
.5&.765&1.228&1.265&.12&.265&.22\\
.765&.82&1.228&1.323&.28&.33&.19\\
.82&1.125&1.228&1.32&.56&.47&.18\\
.5&.765&1.265&1.323&.14&.36&.25\\
.82&1.125&1.32&1.521&.48&.64&.18\\
.5&.82&1.323&1.42&.25&.56&.25
\end{array}
\]
Since \(D\ge0\) and \(p\ge.304\), one has \(L\ge-1.096,\ p<1.521\) here; additionally at \(L\le .82\), \(p<1.42\). This accounts for the upper support cutoff in the last row. Use the left derivative at \(L=9/8\), the more expensive option.

The exact rational check V197.py gives 17133 leaves including empty ones, depth at most 18; across all 105 rows A exceeds .0211136, and the final sign exceeds .00010039. See V197.out. The variable choices in the table change only pointwise completions, never the global fields.

