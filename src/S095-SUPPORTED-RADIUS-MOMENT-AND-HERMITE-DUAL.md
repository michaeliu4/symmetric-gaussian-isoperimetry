# S95. A principal-radius probability law for the mixed moment; an exact two- or three-point comparison

This is an analytic consequence of S2, S80 and R98 for a compact positive-support smooth convex centrally symmetric ordinarily even stable core, $H=u-b$ with $0<b<2$, true active rank $n=d+1$, using **actual** $b$. It does not assume an unweighted curvature bound or classify the underlying body. The radii below are auxiliary, not points of the body.

Let $T=E[x\nu^\top]$, $N=E[\nu\nu^\top]$, $D=(1-Eq)/b$, $U=Eu=\mathrm{tr}\,T$, and put
\[
 k=b+2/b+D,\quad l=\tfrac12(k-\sqrt{k^2-12}),\quad
 W=\tfrac12(k+\sqrt{k^2-12}).
\]
There is a **single probability law** $\pi$ on $[l,W]$ with
\[
 E_\pi w=U,\qquad E_\pi w^2=d+bU,\qquad E_\pi(1/w)\ \mathbf{\ge}\ D.
 \tag{95.1}
\]
For every real shift $\zeta$,
\[
 \|(T-\zeta N)^\circ\|_F^2
 \le E_\pi g(w)-(U-\zeta)^2/n,\qquad
 g(w)=(w-\zeta)^2/(w^2-bw+1).
 \tag{95.2}
\]
In particular $s=d+bU-U^2\in[0,(U-l)(W-U)]$.

**Proof.** In the eigenbasis of $T^{-1/2}NT^{-1/2}$ write eigenvalues $z_i$ and $t_i=T_{ii}$. The S80 sandwich is
\[
 L(z)=(D+2/b-2z)^{-1}\le T\le G(z)=(z+1/z-b)^{-1}
\]
in Loewner order, with RHS and LHS diagonal spectral functions. Thus $3z+1/z\le k$, equivalently $w=1/z\in[l,W]$. The scalar S2 trace is $\sum_i t_i z_i^2=\mathrm{tr}(NT^{-1}N)\ge D$. To see the shift-independent interpolation directly, set $K=I-\zeta\operatorname{diag}(z_i)$, $Y=|K|^{1/2}T|K|^{1/2}$. Then
\[
 \mathrm{tr}(T-\zeta N)^2=\sum_{ij}K_iK_jT_{ij}^2
 \le\mathrm{tr}\,Y^2
 \le\sum_i K_i^2[(L_i+G_i)t_i-L_iG_i]
\]
by $\mathrm{tr}[(Y-|K|L)(|K|G-Y)]\ge0$. Replace each atom $(t_i,z_i)$ by its interpolation on $(L_i,z_i),(G_i,z_i)$ preserving $t_i$. Now replace each atom $(L(z),z)$ by its interpolation in L between the two endpoint z's where L=G. Throughout, preserve the total mass n and the sums $\sum t=U,\sum tz=1$; in the last step $Lz=((D+2/b)L-1)/2$ is affine. The sum of $tz^2$ does not decrease, by convexity of $(Lz)^2/L$ in L. The sum of $(t-\zeta tz)^2$ after the first step is the last upper bound displayed above, and does not decrease in the second step by the same affine observation. Neither interpolation uses $\zeta$. A collapsed interval needs no second step. For the final atoms assign their weights multiplied by $tz$ to $w=1/z$. This gives probability since $\sum tz=1$. There $tz=(w^2-bw+1)^{-1}$, so (95.1) follows from the three preserved sums and the convexity inequality. The corresponding shift-square sum is $E_\pi g$. Subtract the squared trace divided by n. Finally $E_\pi[(w-l)(W-w)]\ge0$ gives the variance bound.

**Two-atom formula and its exact range.** If $s=0$ the law is concentrated at U, and (95.2) gives zero. This covers $U=l,W$ and $l=W$. If $s=(U-l)(W-U)$ with $s>0$ there is only the endpoint law. Hence assume
$0<s<(U-l)(W-U)$. Put
\[
 y_0=U-s/(W-U),\qquad y_1=U+s/(U-l).
\]
Then $l<y_0<U<y_1<W$. The two-atom law $\pi_0$ at $y_0,W$ has weights $(W-U)/(W-y_0),(U-y_0)/(W-y_0)$, giving the prescribed first two moments. Likewise $\pi_1$ at $l,y_1$ has those moments. Write $D_i=E_{\pi_i}(1/w)$. Among all laws with just these two moments $D_0$ is the minimum and $D_1$ the maximum: indeed the quadratic interpolating $1/w$ doubly at y and at an endpoint B has residual
\[
 Q_{1/w}-1/w=(w-y)^2(w-B)/(B y^2 w);
\]
use $(y,B)=(y_0,W)$ and $(y_1,l)$ respectively. In particular (95.1) implies $D\le D_1$.

For any $l<y<W$ define
\[
 c_y=\frac{g(W)-g(y)-(W-y)g'(y)}{(W-y)^2},\qquad
 B_\delta(w)=g'(y)+c_y(w+W-b)+\frac{\delta}{W y^2}(w-b+1/w).
\]
If $\delta\ge0$, $B_\delta(l)\le0,\ B_\delta(W)\le0$, then
\[
 \begin{split}
 E_\pi g \le {}&g(y)+g'(y)(U-y)+c_y\{s+(U-y)^2\}\\
 &+\delta\left[\frac1y-\frac{U-y}{y^2}+
       \frac{s+(U-y)^2}{W y^2}-D\right].
 \end{split}                                                    \tag{95.3}
\]
Indeed for the quadratic Hermite interpolant Q to $g+\delta/w$, doubly at y and at W,
\[
 (w^2-bw+1)(Q-g-\delta/w)=(w-y)^2(w-W)B_\delta(w).
\]
The part for g follows by the roots and the top two coefficients, the rest by the reciprocal formula. Convexity of $B_\delta$ makes this residual nonnegative, and (95.1) gives (95.3). Hence taking $y=y_0$, $\delta=0$ when the two sign tests pass gives $E_\pi g\le E_{\pi_0}g$; this is sharp **for the scalar relaxation** if $D\le D_0$.

**Three-atom formula.** For $D_0\le D\le D_1$ let
\[
 y=\frac{(l+W)U-(d+bU)-lW}{l+W-U-lWD}.
\]
Then $y\in[y_0,y_1]$. The numerator is the positive slack in the variance bound. The denominator is positive even at $D_1$, integrating $(w-l)(W-w)/w$ under $\pi_1$. At $D=D_i$ the formula gives $y=y_i$, and it is increasing in between. Let $\pi_*$ be the law on $l,y,W$ with those first two moments: the weights on $j\in\{l,y,W\}$ are
\[
 \frac{s+(U-i)(U-k)}{(j-i)(j-k)},\qquad \{i,j,k\}=\{l,y,W\}.
\]
These integrate quadratics by interpolation and are nonnegative by the range of y and the variance bound. The formula for y is exactly $E_{\pi_*}[(w-l)(w-y)(w-W)/w]=0$ solved for the prescribed reciprocal moment D. Choose $\delta$ by $B_\delta(l)=0$. If $\delta\ge0$ and $B_\delta(W)\le0$, (95.3) now equals $E_{\pi_*}g$, so is sharp for the relaxation. These are explicit sign checks, **not assumptions to discard**. For a fixed auxiliary y and stripwise common bounds on $l,W$, (95.3) also gives a reusable affine return in $U,D$ since $s+(U-y)^2=d+bU-2yU+y^2$.

The scalar relaxation need not be a genuine contact law. In particular the inequality on its reciprocal moment points upward; one cannot infer from $D_0$ a lower bound on D. No end-of-arc or full-target exclusion is asserted by this note alone.

### S95a. An automatic sign region

Suppose $0<b\le1,\ b/2\le\zeta<1$. Write $A=2\zeta-b,\ B=1-\zeta^2$ and $J(x)=x^2-bx+1$. Both sign checks above are automatic (including the maximal $\delta$ with $B_\delta(l)=0$) whenever
\[
 y\ \ge\ b+A/B+\sqrt{1+bA/B+(A/B)^2}.
\]
Thus at the natural shift $\zeta=b/2$ it is enough that $y\ge b+1$. In fact put $p=g'(y),\ e=(g(y)-yp-\zeta^2)/y^2,\ \kappa=-c_y$. Then
\[
 pJ(y)^2=A(y^2-1)+B(2y-b),\quad
 eJ(y)^2=B[(y-b)^2-1]-A(2y-b),\quad
 \kappa=(pW+e)/J(W).
\]
The hypothesis yields $p>0$, $0\le e\le yp/2$. As $lW=3$,
\[
 -B_0(l)=[2p+(l+W-b)e]/J(W)>0.
\]
At $\delta$ chosen so $B_\delta(l)=0$, $B_\delta(W)\le0$ is equivalent by subtraction to $\kappa\ge2\delta/(3Wy^2)$, or $p(W^2-3bW+5)\ge e(W+b-l)$. This follows since $e/p\le W/2$ and $W^2-7bW+13>0$. The conclusions hold for every smaller nonnegative $\delta$ as well. For both principal representations it suffices to check the bound on $y_0$ since the three-point interior node is no smaller.

**Independent internal check.** The coordinator checked the supported-law construction, both reciprocal moment directions, the Hermite residual and sharp scalar support laws. In S95a, the exact comparison (2e\le yp) also follows by writing (yp-2e) in the positive (A,B) basis; the final quadratic is positive since (49b^2<52). The automatic sign region remains a hypothesis to check at each contact.
