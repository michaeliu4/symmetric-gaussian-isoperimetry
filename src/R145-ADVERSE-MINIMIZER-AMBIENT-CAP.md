# R145. Effective ambient cap for an adverse prescribed-dimensional minimizer

Let $v=.5-\delta$, $0<\delta<\tau_{7,8}-.5$, and use G029, B053 and T129 at the **dimension-free** profile. Suppose a centrally symmetric minimizer in prescribed ambient dimension N at v has $H=u+b$ with $b>0$, $U=E u>0$ and the S6/T31 regularity and cutoff assumptions. Then
\[
                 N+1 < \frac{4}{(3\delta)^2}.
\]
In fact at $v=1-\tau_{k,k+1}$, $k\ge9$, 
\[
                 N+1 < \frac{2500}{361} k < 6.93 k.                \tag{145.1}
\]
Neither positivity of a deficit nor any upper or lower estimate of this chamber's own b is required. The improvement to the second bound is a scalar estimate on the pressure of a **different**, dimension-free minimizer.

## 1. Excluding a spare coordinate

If $I_N(v)=I_\infty(v)$, the product of the minimizer with one free Gaussian line is minimizing. But the even zero-mean variation $u(x)(y^2-1)$ has index form proportional to $\mathcal Q(u)+2E u^2=-bU<0$, by $\mathcal Lu=2u+b$. The S6/T31 cutoffs justify the computation in the noncompact/singular case; for example use compact even cutoffs on the regular part giving form convergence for u, and independent compact even approximations of $y^2-1$ of exactly zero Gaussian mean converging in $H^1$. Thus $I_N(v)> I_\infty(v)$.

Take a G029 compact convex effective minimizer of dimension n at $m=.5+\delta$ attaining $P_*=I_\infty(m)$, $H=u-\beta$ with its own positive pressure $\beta$. Necessarily $N<n$, else lift that minimizer or its complement. By T129's strong concavity ($I_\infty(.5+\delta)+1.5\delta^2$ concave), first variation and B053,
\[
 \beta\ge 3\delta,\qquad P_*\ge c-\beta\delta+1.5\delta^2,\qquad c=1/\sqrt\pi .
\]
R27 gives $n+1\le 4/\beta^2$ (also true for a strip by $\beta<.38$, T129). This proves the first bound.

## 2. The sharper pressure floor

At the crossing put $\lambda=1/\sqrt k\le1/3$. We show $\beta>.76\lambda$. Otherwise write $b_0=.76\lambda,\ \delta_0=.184\lambda\le\delta$ by S98s. If necessary exclude a strip directly since its pressure at mass $>.5$ exceeds .67. S59/T132's exterior Jensen comparison and R27 give
\[
  \frac{.5-\delta}{P_*}\ge D(\beta/2,\beta).
\]
Indeed the model parameter is $1/U_*\ge\beta/2$ and D is increasing in that parameter.

For $0<y\le.254$,
\[
 D(y/2,y)=\int_0^\infty e^{-t^2/2-yt}
     [(1+yt/2)e^{-yt/2}]^{4/y^2-2}dt
 \ge L(y)=\sqrt\pi/2-5y/12+.203y^2-.127y^3 .
\]
To verify, lower-bound the exponent beyond $-t^2$ by $z=-yt+yt^3/6+y^2t^2/4-y^2t^4/16-y^3t^3/12$ using the global quartic log lower bound. Integrate $e^{-t^2}(1+z+z^2/2+z^3/6)$. With $p=\sqrt\pi$ the result is
\[
 p/2-5y/12+11p y^2/96-109y^3/864
 +1621p y^4/49152-53 y^5/2304
 +22205p y^6/3145728-25y^7/4608-35p y^8/98304-y^9/864 .
\]
The terms from the fourth power on have positive sum by $y\le.254$, giving L.

The function L decreases, is positive and is at most $p/2-.36y$. Hence
\[
 0\ge L(b_0)(1-p b_0\delta+1.5p\delta^2)-p(.5-\delta).
\]
The right hand side increases in $\delta$ since $b_0 L(b_0)<1$. At $\delta_0$ it is at least
\[
 p\delta_0-5b_0/12+.203b_0^2-.127b_0^3
    -p(p/2-.36b_0)(b_0\delta_0-1.5\delta_0^2)
 >\lambda(.00946-.02264\lambda-.01257\lambda^2)>0.
\]
This contradiction proves the pressure floor and (145.1).

**Scope.** Thus at every relevant prescribed knot $(N-1)^{1/2}\lambda$ is in $[1,2.64)$ in the adverse case, when $N\ge k+1$. This permits bounded-rank-ratio estimates, such as S98r under its separate smallness and regularity requirements. No new profile values in that extreme smallness regime are asserted, and the estimate alone does not exclude a remaining adverse saddle.
