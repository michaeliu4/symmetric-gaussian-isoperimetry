# R154. A same-pressure radial identity, and a conditional finite aperture

**Scope.** This is a signed-intercept obstruction, not a full exclusion. Consider a smooth compact centrally symmetric stationary convex core in dimension \(d+1\), with positive support \(u=x\cdot\nu\), \(H=u-b\), \(A=d\nu,\ \Pi=I-\nu\nu^\top,\ X=x-u\nu,\ G=|X|^2\). Write \(P,m\) for Gaussian perimeter and volume, E for normalized Gaussian surface measure. Put
\[
 R-d/R=b,\quad R>0,\quad e=R^{-2},\quad B=bR,\quad
 l=|x|^2-R^2,\quad v=R(u-R),\quad p=u/R=1+ev,
\]
\[
 Z=|x-R\nu|^2=l-2v=G+ev^2,\qquad W=|\Pi-RA|^2.
\]
For chi density \(\rho=\rho_{d+1}\) and distribution \(F\), write \(C=P+b(m-1/2),\ C_b=\rho(R)+b(F(R)-1/2)\).

At a positive T133 maximizing contact in **bottom effective rank** \(d+1=k+1\),
\[
                         C<C_b.                                   \tag{154.1}
\]
Indeed, if the reference knot mass is \(w<m\) and common exterior hazard is \(H_*\), then \(C=J(w)+b(w-1/2)-(H_*-b)(m-w)\), with \(H_*>b\), and the same-pressure rank-\((k+1)\) ball maximizes \(j_{k+1}(y)+b(y-1/2)\). This last argument does not transfer (154.1) to arbitrary higher ranks.

In §§1–2 we derive an exact identity and its finite estimate. The identity requires neither stability nor a cap on the radial range. The estimate is
\[
 \boxed{\;
 \frac{8(C-C_b)}{P e^2}\ge
 E\big[\tfrac{4-B}{3} l G-G^2+\tfrac12 l^2pW
           -e(.30l^2+.15 Z^2)\big]
 \;}                                                               \tag{154.2}
\]
when \(1\le B\le1.15,\ 0<e\le1/9,\ -1\le l\le7\) everywhere. In §3 we deduce that any such bottom T133 obstruction must have \(EG^2>.69 EG\), or \(>.89 EG\) at \(b\le.20\). Here \(EG^2=E(G^2)\). Only the last inference uses the odd free-line test. The two-sided shell hypothesis is **not** proved automatic.

## 1. Exact separation

Set \(s=\sqrt{R^2+l}\),
\[
 T(l)=\frac{\rho(R)-b\int_R^s\rho(t)\,dt}{(s/R)\rho(s)}.
\]
The radial area formula \(P\,dE=\rho(s)(s/u)\,d\sigma\) for uniform angular measure \(\sigma\) gives
\[
 (C-C_b)/P=E(1-pT),\qquad
 2(1+el)T'=e[(l+B-1)T-B],\qquad T(0)=1.
\]
These are exact even far from the pressure radius. Define
\[
 h_1=l^2/4-l/2,\quad h_2=l^4/32+(B-7)l^3/24+(3-B)l^2/8,
 \qquad D=(T-1-e h_1-e^2 h_2)/e^3 .
\]
Then \(D(0)=0\), and
\[
 \begin{split}
 2(1+el)D'-e(l+B-1)D &=P_5,\\
 P_5=(l+B-1)h_2-2l h_2'
 &=l^5/32+(7B-55)l^4/96\\
 &\qquad+[(B-7)^2+3(3-B)]l^3/24-(5-B)(3-B)l^2/8 .
 \end{split}
\]
The Gaussian surface drift \(\mathscr D\) gives
\[
 \mathscr D l=-2l+2Bev,\quad \nabla l=2X,\quad
 \tfrac12\mathscr D Z=-Z+pW+2ev^2 .
\]
For the last formula use \(\nabla(x-R\nu)=\Pi-RA\), \(\mathscr D \nu=-|A|^2\nu,\ \mathscr D x=-x+b\nu\), and \(|A|^2=1+e(W-B+2v)\). Thus for any piecewise \(C^1\) continuous f,
\[
 \mathcal P(f)=(l-Bev)f(l)-2G f'(l),\qquad E\mathcal P(f)=0 ,
\]
and pairing the drifts of Z and \(l^2\) gives
\[
           E[l^2 Z-4G Z-2Bev lZ+l^2(pW+2ev^2)]=0.                    \tag{154.3}
\]
Add to \(8(1-pT)/e^2\) the bracket in (154.3) divided by two and
\(
 2\mathcal P(l)/e+\mathcal P(l^3)/4-(4-B)\mathcal P(l^2)/3 .
\)
Expanding \(G=l-2v-ev^2\) proves
\[
 \frac{8(C-C_b)}{P e^2}
   =E[\tfrac{4-B}{3}lG-G^2+\tfrac12 l^2pW+eK],                      \tag{154.4}
\]
\[
 K=ev^4+l(\tfrac52l+3B-4)v^2-
 \big[\tfrac14l^4+\tfrac{7B-28}{12}l^3+
                     \tfrac{B^2-4B+9}{3}l^2\big]v-8pD.
\]
In particular there is no term cubic in v and no residual first-moment cost from centering around \(R\) rather than the mean of u. The angular remainder can equivalently be left under angular probability:
\[
 EpD=(1/P)\int (s/R)\rho(s) D(l)\,d\sigma.
\]

## 2. A finite signed ODE comparison

Use polynomials
\[
 D_0=\tfrac12\int_0^l P_5,\qquad
 D_1=\tfrac12\int_0^l[(t+B-1)D_0(t)-2tD_0'(t)]\,dt,\qquad
 D_* = D_0+e D_1+e^2 D_2
\]
with
\[
 D_2=\begin{cases}-l^5/2& l<0,\\(.08-.011l)l^5&l\ge0.\end{cases}
\]
The signed polynomial
\[
 J_0=\operatorname{sgn}(l)
 [2(1+el)D_*'-e(l+B-1)D_*-P_5]/(e^2l^4)
\]
is positive on each side after cancellation. Since \(D_*(0)=D(0)\), the integrating factor for the scalar ODE yields \(D_*\ge D\) also on the **backward** side. Replace D by \(D_*\) in K, which gives a lower bound since \(p>0\).

Define
\[
 f=\frac B{12}l^2+\frac{-10B^2+100B-150}{240}l^3+
           \frac{80-14B}{240}l^4-\frac1{48}l^5,\qquad
 \theta=\begin{cases}.95&l<0,\\.47&l\ge0.\end{cases}
\]
The test \(\theta f\) is \(C^1\) at zero. Up to the nonnegative \(ev^4\), the expression
\[
 K|_{D_*}+.30l^2+.15 Z^2-\mathcal P(\theta f)
\]
is a quadratic \(a_2 v^2+a_1 v+a_0\), with
\[
 \begin{split}
 a_2&=\tfrac52l^2+(3B-4)l+.60-2\theta e f',\\
 a_1&=-l^4/4-(7B-28)l^3/12-(B^2-4B+9)l^2/3
          -.60l-8eD_*+\theta(eBf-4f'),\\
 a_0&=.45l^2-8D_*-\theta l f+2\theta l f'.
 \end{split}
\]
It is nonnegative for every real v. For reproducibility, the only coefficient tests needed in this estimate are as follows. On the full \(1\le B\le23/20,\ 0\le e\le1/9\), the tensor Bernstein lower margins are

| l | \(J_0\) | \(a_2\) | \((4a_2a_0-a_1^2)/l^2\) |
|---|---:|---:|---:|
| \([-1,0]\) | .287 | .600 | .189 |
| \([0,2]\) | .082 | .091 | .079 |
| \([2,7]\) | .029 | 8.13 | 5.13 |

The degrees in \((l,B,e)\) are respectively \((5,4,1),(4,2,1),(14,6,6)\), after cancelling the displayed factors. To reproduce, in each variable on \([a,b]\) send \(x^j\) to the row with entries
\(\sum_{i=0}^{\min(j,k)}\binom{j}{i}\binom{k}{i}a^{j-i}(b-a)^i/\binom{n}{i}\)
for \(0\le k\le n\), where n is its indicated degree. The determinant then gives the bound also at zero by continuity. Integrating proves (154.2).

## 3. Bottom-rank consequence

At a positive T133 contact as above, \(d=k\ge8\). We have \(1<B\le1.15\) and \(e=1/(k+B)<1/9\). For \(k\ge9\) use S98s §1: \(1<b\sqrt k\le1+.413/k\), and write \(B=\beta(\beta/(2k)+\sqrt{1+\beta^2/(4k^2)})\), \(\beta=b\sqrt k\). For \(k=8\) use the V77 knot bracket \(b_9(\tau_{8,9})>.35531>1/\sqrt8\) and \(b<.38\); in particular \(.38(.19+\sqrt{8+.19^2})<1.15\). At \(b\le .20\) one has \(k>25,\ e\le .04,\ B\le1.045\).

Put \(M=EG\), positive for a nonsphere; the centered ball cannot realize a strict deficit. Odd free-line stability for \(ux\), as available for an actual dimension-free minimizer, gives the exact inequality
\[
 E lG=(2-B)M+Q_1(ux)\ge(2-B)M .                                    \tag{154.5}
\]
Indeed \(\operatorname{div}_\gamma X=-l+Bev,\ \nabla G=2(\Pi-uA)X\) and \(Q_1(ux)=E u[bG-2A(X,X)]\) by R151.

Suppose the shell \(-1\le l\le7\) holds. Then \(u\ge\sqrt{R^2-1}\) by convexity and the concentric interior ball. Therefore \(0\le G\le Z\le7+2/(1+\sqrt{8/9})<8.04\). Write \(J_2=El^2,\ K_2=EZ^2\). The test \(\mathcal P(l)\) and \(v=(l-Z)/2\) give
\[
 J_2\le2M+\tfrac{1.15}{36}(3J_2+K_2).
\]
Also
\[
 E(Z-G)=\tfrac e4 E(l-Z)^2
      \le(J_2+K_2-1.7M)/34,
\]
using \(l\ge-1\), (154.5) and \(4/e\ge36\). Consequently
\[
 K_2\le EG^2+\tfrac{16.1}{34}(J_2+K_2-1.7M).
\]
If \(EG^2\le .69M\), these two linear inequalities give \(J_2\le2.4M,\ K_2\le2M\) (the pair is a strict supersolution and both row sums are below one). Thus (154.2) divided by M is bounded below by
\[
 \frac{(4-1.15)(2-1.15)}3-.69-(.30\cdot2.4+.15\cdot2)/9>0,
\]
contradicting (154.1). At \(b\le.20\), if \(EG^2\le.89M\) use \(J_2\le2.4M,\ K_2\le3M\) and the positive lower bound
\[
 (4-1.045)(2-1.045)/3-.89-.04(.30\cdot2.4+.15\cdot3)>0 .
\]

Thus any bottom-rank obstruction must have a squared radial drop beyond 1, a squared radial excess beyond 7, or the indicated large tilt moment. The estimate does not exclude these alternatives or claim any further profile interval.