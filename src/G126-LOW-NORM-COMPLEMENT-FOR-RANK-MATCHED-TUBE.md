# G126. A single global low-curvature supersolution and the last left shoulder of G125

In G125 notation assume \(a^2\le1/78,\ .3326\le b/a\le.438,\ b\le.05,\ s_*\in[.9978,1],\ 1\le p_*/c_*\le1+.05570a^2,\ 4\le L\le4+2.5a^2\), with \(c_*=1/\sqrt\pi\) and the G125 spline. Then
\[
                W=S-L(Y-1)>0\qquad (0\le s\le.8,\ 0\le\alpha\le1).
\]
Use this s-sector with \(\delta=0\) in (125.2), assigning the endpoint \(s=.8\) either to this sector or to the central sector with its own strengthened comparison there. These estimates do not presume a free Gaussian direction.

## A supersolution valid on the full half-line

Write \(p=1+s^2,\ v=s^2/p,\ F=\sqrt{2/p},\ w=s/p\), and put
\[
 A=Fv^2(-.5+.77v)+.05v^5,\qquad
 B=(1-v)(F/2-1.5)+.10+.6v^4,\qquad
 U=F+\alpha^2 A+b^2 B .
\]
For the **original** T127 tilted tube \(Y_T\), i.e. constant weight \(c_*\) and signed weight \(.75b\), one has \(Y_T\le U\) on all \(s\ge0\) for \(0\le b\le.05,\ 0\le\alpha\le1\).

Here is the ODE proof. Use \(y=\frac12\log p\) and G124's operators
\[
 L_0=\partial_y+1,\quad L_1=-v^2(1-v)\partial_{yy}+w^2(4v-3)\partial_y,\quad
 L_2=w(2v-1)\partial_y+2w(1-v),\quad L_3=1-v.
\]
The equation of V87/S98k is \(L_0Y_T+\alpha^2L_1Y_T+\alpha b L_2(Y_T-1.5)+b^2 L_3(Y_T-1.5)=0\).
It applies up to \(\alpha=1\) by continuity (or scaling the argument inside the defining integral to differentiate with fixed cutoff). At zero \(U(0)=\sqrt2+(\sqrt2/2-1.4)b^2\), whereas \(Y_T(0)\le\sqrt2-.75 b^2\) as in S98k. At infinity \(U(\infty)=.05\alpha^2+.70b^2\ge0=Y_T(\infty)\).
Substitution gives the residual
\[
 \alpha^2 D_0+\alpha b D_1+b^2 D_2+
 \alpha^4 E_0+\alpha^3 b E_1+\alpha^2 b^2 E_2+\alpha b^3 E_3+b^4 E_4 ,
\]
where
\[
 (D_0,D_1,D_2)=(L_1F+L_0A,\ L_2(F-1.5),\ L_3(F-1.5)+L_0B),
\quad(E_0,E_1,E_2,E_3,E_4)=(L_1A,L_2A,L_3A+L_1 B,L_2B,L_3B).
\]
This is nonnegative by the following binomial coefficient bounds. Split according to which of \(\alpha,6b\) is larger and put \(t\in[0,1]\):
\[
 \begin{aligned}
 \text{I: } b=\alpha t/6:&\qquad \sum_{i=0}^2D_i(t/6)^i+\theta\sum_{i=0}^4 E_i(t/6)^i;\\
 \text{II: } \alpha=6bt:&\qquad \sum_{i=0}^2D_i(6t)^{2-i}
                        +(\theta/400)\sum_{i=0}^4 E_i(6t)^{4-i}.
 \end{aligned}
\]
These are the normalized expressions after division by \(\alpha^2,b^2\), respectively, at \(\theta=\alpha^2,400b^2\); since they are affine in \(\theta\), take just 0 and 1.

Substitute \(s=2\xi/(1-\xi^2)\), so \(v=4\xi^2/(1+\xi^2)^2,\ w=2\xi(1-\xi^2)/(1+\xi^2)^2,\ F=\sqrt2(1-\xi^2)/(1+\xi^2)\) and \(\partial_y=(1-\xi^4)\partial_\xi/(4\xi)\). Clear \((1+\xi^2)^{16}\); the bidegrees in \(t,\xi\) are at most \(4,32\). The display gives **lower bounds** for the minimum nonzero Bernstein coefficients in these degrees on the unit t interval times each of the five consecutive equal subintervals in \(\xi\). For I in the first subinterval the coefficients of indices \((0,0),(0,1),(1,0)\) vanish; no other zeros are needed.
\[
\begin{array}{c|ccccc}
 I,\theta=0 &.00045&.29&2.12&14.7&176\\
 I,\theta=1 &.00045&.15&.148&22.8&186\\
 II,\theta=0&.099&.21&.69&49.4&1820\\
 II,\theta=1&.098&.21&.68&49.5&1821
\end{array}
\]
These are direct coefficient checks: for each variable of degree n on \([l,h]\), replace \(x^i\) at coefficient index k by
\(\sum_{j=0}^{\min(i,k)}\binom ij l^{i-j}(h-l)^j\binom kj/\binom nj\). Apply independently in each variable; both \(\sqrt2=1.414213562373095,\ 1.414213562373096\) endpoints suffice, since dependence is affine. The ODE minimum principle now proves the stated global upper bound.

## Paying the shifted density and pressure on the low sector

On \(0\le s\le.8\), \(A\le0,\ B<0\) by their formulas (\(v\le16/41\)); hence \(U\le F\). The new density gives
\[
 Y\le(1+.0597a^2)Y_T\le U+.0597a^2F,
\]
since \(.05570/(1-.75\cdot.05/c_*)<.0597\). Let \(h_0,k_0\) be the left spline continued from the **reference knot** \(s_*=1\) with slope \(-.265\) on \([.4,1]\) and slopes \(-.12,0\) on \([.2,.4],[0,.2]\), using \(h_0(1)=1.215,\ k_0(1)=.2692\). Then
\[
 h_0-.000584\le h\le h_0,\qquad k_0\le k\le k_0+.00044
\]
as in G125 §6. Write
\[
 \begin{aligned}
 M&=s h_0^2/.96+.1225s+.3185-k_0,\\
 D&=(1-s^2)[(h_0-.000584)^2-.455^2-s(k_0+.00044)]-4(F-1),\\
 T&=.013+.805(.105+.7s)/3.02-2.5(F-1)-4.033\cdot.0597 F .
 \end{aligned}
\]
Because \(f\le f_*\le.805,\ 2f_* f-f_*^2\ge .805(.105+.7s)\) and \(b/R\ge a^2/3.02\) (use \(Ra\le1.00282\)). Since \(F\ge1,\ 4\le L\le4+2.5a^2\le4.033,\ 1-b\alpha s\ge.96\), it follows that
\[
 W\ge D+a^2(T-.013)+4(-A)\alpha^2+4(-B)b^2-b\alpha s^2 M .
\]
The last three terms are at least \(.12 b^2\ge .013a^2\) by completing the square, using
\[
                      J=16(-A/s^4)(-4B-.12)-M^2\ge0 ,
\]
where the quotient is continued at zero. Consequently \(W\ge D+a^2 T>0\) if \(D>0,\ D+T/78>0\).

For completeness the following are lower Bernstein coefficient bounds by that same elementary formula in \(\xi\), using both indicated \(\sqrt2\) endpoints. In the first two columns multiply by \((1-\xi^2)^5(1+\xi^2)\) and take degree 12. In the J column multiply by \((1+\xi^2)^{18}(1-\xi^2)^6\) and take degree 48. Use each spline piece on the slightly enlarged interval given.
\[
\begin{array}{c|c|ccc}
 s &\xi&D&D+T/78&J\\
 [0,.2]&[0,.09903]&.063&.047&27.78\\
 [.2,.4]&[.09901,.19259]&.045&.033&21.44\\
 [.4,.8]&[.19258,.35079]&.00260&.000090&.285
\end{array}
\]
In J simplify \(F^2=2/p\) first so the polynomial is affine in \(\sqrt2\). These univariate signs finish the low sector.
