# S98zzy. The sharp conditional angular replacement has only two off-axis curvatures

Let G170's closed Gaussian stationary convex core have dimension \(d=n-1\), not counting the normal. Use its notation \(s=|A|>0,\ q=s^2,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ K=|\nabla A|^2-|\nabla s|^2,\ G=\operatorname{tr}A^4-q^2x^2\). We prove a dimension-dependent reduction holding for **every** Gauss weight \(\omega>0\), not involving stability or pressure. At fixed singleton, its principal fraction, and x, one need only test a spectrum in which **all but one of the other principal fractions are equal**. The exceptional fraction is the largest *among those others*. The assertion is sharp for the pointwise Codazzi quadratic, not an assertion that an extremal hypersurface realizes the spectrum.

In particular for \(n\le48\),
\[
 E[q|\nabla x|^2+\omega G]\le c\,EK,\qquad
       (\omega,c)=(2,1.453),(3.2,2.051),(9,5.377).
\]
These constants can be used instead of R269 in its signed and ordinary two-square applications, with the same \(t_\omega=3.2t/\omega\). This is not a rank exclusion.

## 1. A two-moment extremum

Let \(z_1,\dots,z_{m+1}\ge0,\ \sum z_j^2=1,\ w=\sum z_j^3\), \(m\ge1\). There is a unique pair \(0\le l\le v\le1\) satisfying
\[
 m l^2+v^2=1,\qquad m l^3+v^3=w .
\]
Indeed \(v^3+(1-v^2)^{3/2}/\sqrt m\) increases strictly from \(1/\sqrt{m+1}\) to 1 on \([1/\sqrt{m+1},1]\). By the power mean inequality applied after removing the largest entry, \(\max z_j\le v\). Zero padding is allowed.

For \(\tau\ge0\), put
\[
 H_\tau(z)=\sum_j\frac{z_j^2}{1+\tau z_j}
        \binom1{z_j}(1,z_j).
\]
Then
\[
 H_\tau(z)\preceq H_\tau(l,\ldots,l,v).                                      \tag{Y.1}
\]
It suffices by continuity to prove this for \(\tau>0\) and \(l>0\); when \(l=0\) the vectors agree up to permutation. Set \(r=(\tau+2/l+1/v)^{-1}\). There exist real \(A_0,B_0,C_0\) and \(\gamma>0\) with
\[
 (1+\tau y)(A_0+B_0y^2+C_0y^3)-y^2
     =\gamma (y-l)^2(v-y)(y+r).
\]
Choose \(\gamma\) by evaluation at \(-1/\tau\); it is positive since \(r<1/\tau\). Adding \(y^2\) to the right makes it divisible by \(1+\tau y\), and the quotient has no linear term by the defining logarithmic slope at zero. Summing the resulting majorant of \(y^2/(1+\tau y)\) proves (Y.1) in the first entry. The other entries follow: for arbitrary \(a,b\), divide \((a+by)^2\) by \(1+\tau y\); the remainder is \((a-b/\tau)^2\), and the degree-one quotient is already priced exactly by \(\sum z_j^2,\sum z_j^3\).

## 2. Exact transfer of the singleton block

The V93 identity \(E\mathcal P=-EG\) reduces the claim to \(cK+\omega\mathcal P-q|\nabla x|^2\ge0\). Distinct triples are covered by \(c>\omega/3\). For fixed singleton i in G173, put \(t=\alpha_i,\ h=\sqrt{1-t^2},\ p=h^2,\ r_j=\alpha_j,\ z_j=r_j/h\) for \(j\ne i\). Use \(m=d-2\) or pad with zeros to any larger m. If h is zero, the block is nonnegative directly; otherwise \(x=t^3+wh^3\).

In the notation of G170 take \(v_j=\nabla_iA_{jj}\), \(R=\sum_{j\ne i}r_j v_j,\ Z=\sum_{j\ne i}r_j^2 v_j\). Only the terms
\[
 R,\quad Z,\quad \sum_{j\ne i}(D+4\omega t r_j)v_j^2,
 \qquad D=3c-\omega t^2>0
\]
carry off-axis derivative data. Subject to the last sum at most D, the moment pair \((R/h,Z/h^2)\) fills a centered ellipsoid, possibly singular, with support function squared \(u^\top H_\tau(z)u\) at u, \(\tau=4\omega th/D\). Thus by (Y.1) one may replace the principal fractions by \(hl,\ldots,hl,hv\), preserving both moments at no larger cost. The unchanged x, t and singleton derivative then ensure no increase of the entire quadratic. Conversely the replacement is an allowed spectrum. This proves the exact reduction, including singular cases.

## 3. Three elementary signs

For \(n\le48\) use \(m=45\). Put \(z_0=l,\ z_1=v,\ P_0=m l^2,\ P_1=v^2,\ L=c+\omega-2\omega t^2,\ N=t(L+\omega t^2),\ f=t(t-hw),\ Y_i=h z_i-x\). By averaging within the equal groups and dividing by p as in G170, the quadratic has the matrix
\[
 \begin{pmatrix}
 A &\sqrt{P_0}B_0 &\sqrt{P_1}B_1\\
 \sqrt{P_0}B_0& F_0&\sqrt{P_0P_1}J_{01}\\
 \sqrt{P_1}B_1&\sqrt{P_0P_1}J_{01}&F_1
 \end{pmatrix},
 \qquad
 \begin{aligned}
 A&=c-9pf^2,\\
 B_i&=-N-\omega t^2 h z_i-9pfY_i,\\
 J_{ij}&=-p(L+\omega th(z_i+z_j)+9Y_iY_j),\\
 F_i&=D+4\omega th z_i+P_i J_{ii}.
 \end{aligned}
\]
The last coordinates are \(\sqrt{P_i}\) times the common derivative ratio \(v_j/r_j\) in the respective group, taken zero for an absent group. Terms with \(r_j=0\) give nonnegative extra cost.

Set
\[
 t=\frac{2u}{1+u^2},\quad h=\frac{1-u^2}{1+u^2},\qquad
 l=\frac{2y}{1+45 y^2},\quad v=\frac{1-45 y^2}{1+45 y^2}.
\]
The needed ranges are \(0\le u\le1,\ 0\le y\le1/(1+\sqrt{46})<.1285\). On clearing the three leading minors by \((1+u^2)^j(1+45y^2)^k\) for \((j,k)=(6,6),(8,8),(10,9)\) respectively, the bidegrees are at most \((2j,2k)\). The ordinary tensor Bernstein coefficients at these degrees, using the full y interval \([0,.1285]\) and cutting u once as indicated, have the following strict lower bounds on both rectangles:
\[
\begin{array}{cc|c|rrr}
 \omega&c&u\text{ cut}&1&2&3\\\hline
 2&1.453&.48575&1.17&5.30&.465\\
 3.2&2.051&.430&1.86&11.62&3.50\\
 9&5.377&.354&5.36&86.65&8.90
\end{array}
\]
For reproducibility, the companion plain integer JS transforms a power \(x^i\) on \([a,b]\) at degree d to the j-th coefficient \(\sum_{k\le i}\binom ik a^{i-k}(b-a)^k\binom jk/\binom dk\); it uses that transformation in both variables. Thus the singleton is positive semidefinite, as claimed.