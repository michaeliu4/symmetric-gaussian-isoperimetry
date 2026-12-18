# S96. Stripwise affine angular price with no univariate certificate

An algebraic version of V67 pricing follows directly from [S95](S095-SUPPORTED-RADIUS-MOMENT-AND-HERMITE-DUAL.md). It can serve as a reusable alternative to solving the spectral LP. It is not needed in S94.

Fix $0<b_0\le b\le b_1<2,\  D_0\le D=(1-Eq)/b\le D_1$ with $D_0\le1/U_*,$ $U\le U_*$. Use S95 with two changes: the Loewner upper bound is now $(z+1/z-b_1)^{-1}$ and the lower one $(D+2/b_0-2z)^{-1}$. Thus with $k_j=b_1+2/b_0+D_j$ and $W_j=(k_j+\sqrt{k_j^2-12})/2$, assuming $k_0>\sqrt{12}$, the law has moments
\[
 E w=U,\quad E w^2=d+b_1 U,\quad E(1/w)\ge D,\quad
 l=3/W_1\le w\le W_1,\quad w+3/w\le k_0+D-D_0 .
\]
In (95.2) one uses $J(w)=w^2-b_1w+1$ instead. This follows by identical interpolation with the widened sandwich and the unchanged reciprocal inequality.

Take any fixed $y\in[l,W_0)$, and use the Hermite polynomial of S95 at $W=W_0$ with $b=b_1$ and $\delta\ge0$. Write $P(w)=-B_\delta(w)$ in that notation and require $P(l),P(W_1)\ge0$. Its concavity gives $P\ge0$ on the interval. The Hermite residual is now unfavorable on the upper tail $W_0<w\le W_1$, but there
\[
 w-W_0\le\frac{D-D_0}{1-3/W_0^2}.
\]
Assume $J(W_0)>J(l)$ and choose $J_*\le\min_{[l,W_1]}J$ (e.g. $1-b_1^2/4$). With $P_*=\max(P(W_0),P(W_0)+(W_1-W_0)P'(W_0))$ and
\[
 \lambda_*=\frac{(W_1-y)^2 P_*}{(1-3/W_0^2)J(W_0)(J(W_0)-J_*)},
 \qquad \xi=\lambda_*(n-J_*),
\]
one has
\[
 E g \le E Q-\delta D+\xi(D-D_0)
\]
where Q interpolates $g+\delta/w$. Indeed add $\lambda_*(J(w)-J_*)(D-D_0)$ to Q. This suffices pointwise by the preceding upper-tail bound, $P\le P_*$ there and monotonicity of J there. Average using $E J=n$. Rational bounds suffice by rounding $W_0$ downward only if one includes the extra aperture mismatch; it is simpler to keep the indicated radicals or round $D_0$ down, $D_1$ up.

Thus with $U_c>0$ arbitrary and $0\le \delta-\xi\le b_1U_*^2/(2n)$,
\[
 \|(T-\zeta N)^\circ\|_F^2\le E_\Sigma\left[A+B(u-U_c)-
 (\delta-\xi)(2/U_c-u/U_c^2+2(u-U_c)^2/(b_1U_*^2))\right]
\]
where $A+B(U-U_c)=E_\pi Q-\xi D_0-[(U_c-\zeta)^2+2(U_c-\zeta)(U-U_c)]/n$ is explicit affine by the two moments. Indeed use $D\ge1/U+2\operatorname{Var}(u)/(bU^2)$ from dilation stability and keep the discarded square $-(U-U_c)^2/n$ to convert the variance. This uses no discretization, and all inputs remain selectable stripwise. The cruder variant taking the Hermite comparison directly at $W_1$ uses $\xi=0$ with no tail penalty.

**Independent internal check.** The coordinator verified the widened supported law, the tail slack, the affine expectation and the mean-to-variance compensation. This is an analytic pricing tool only.
