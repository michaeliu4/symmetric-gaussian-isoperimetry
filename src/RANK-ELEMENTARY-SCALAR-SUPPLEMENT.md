# Optional supplement: direct special-function estimates

This is an alternative derivation of the scalar inputs in the rank-selection manuscript, not a historical priority claim. It is not required by the source-based proof.

## Elementary gamma estimates

**Stirling remainder.** Set $B(t)=1/(e^t-1)-1/t+1/2$. Then $B(t)/t$ decreases from $1/12$ and is greater than $1/12-t^2/720$. Indeed with $w=t/2$ this ratio is $(w\coth w-1)/(4w^2)$; strict decrease amounts to
\[
              w^2+w\sinh w\cosh w>2\sinh^2 w,
\]
whose difference has positive coefficients in powers of $w^2$ from degree six in $w$ on, and lower ones zero. For the lower bound multiply $\coth w>1/w+w/3-w^3/45$ by $w\sinh w$. The difference has coefficient at $w^{2j+1}$ times $(2j+1)!$ equal to $2j(2j-2)(4j^2-16)/45$, nonnegative and positive for $j\ge3$.

With the Stirling remainder $\mathcal R$ as defined in the main manuscript, for $x>0$,
\[
                -\mathcal R'(x)=\int_0^\infty e^{-xt}B(t)\,dt .       \tag{2}
\]
The difference at $x$ and $x+1$ on either side equals $1/(2x)+1/(2(x+1))-\log(1+1/x)$ by gamma recurrence and integration; both sides tend to zero (bound the digamma between $\log(x-1)$ and $\log x$ by log convexity for $x>1$). Thus $1/(12x)-\mathcal R(x)$ is strictly decreasing and convex since its negative derivative is the Laplace transform of $t/12-B(t)>0$. Integrating and using leading Stirling gives
\[
                 0<1/(12x)-\mathcal R(x)<1/(360x^3).
\]

**The inverse branches at the mean.** The inverse-branch approach to gamma medians is used in C. Berg and H. L. Pedersen, [*The Chen–Rubin conjecture in a continuous setting*](https://archive.intlpress.com/site/pub/files/_fulltext/journals/maa/2006/0013/0001/MAA-2006-0013-0001-a004.pdf). We give the required estimates directly. For each $r>0$ let $t_-<0<t_+$ be the inverse values of $e^t-1-t$, and define
\[
  \xi(r)=\frac1{1-e^{t_-}}-\frac1{e^{t_+}-1},\qquad c=\frac8{135}.
\]
We claim
\[
       \xi(0)=2/3,\qquad 0<\xi'(r)\le c,\qquad
                  \xi'(r)\ge c(1-r/3).                              \tag{3}
\]
Put $w=(t_+-t_-)/2>0$. Equality of the two deviances gives $e^{t_\pm}=w(\coth w\pm1)$. Define
\[
       h=w\coth w-1,\qquad v=(w^2-h^2)/h=3-g .
\]
Then $r=h+\log(\sinh w/w)$ and $\xi=2/v$. We have $2<v<3$: the first inequality is equivalent to $\sinh w>w$, the second to the strict inequality above for $w^2+w\sinh w\cosh w$. Thus $0<g<1$. Direct differentiation gives
\[
   \frac{dh}{dw}=\frac{h(v-1)}w,\qquad \frac{dr}{dw}=\frac{hv}w,\qquad
   r\ge3h/2
\]
by $dr/dh=v/(v-1)\ge3/2$. At zero $h=w^2/3-w^4/45+O(w^6)$, $v=3-2w^2/15+O(w^4)$, $r=w^2/2+O(w^4)$; hence $\xi$ extends smoothly and $Y=d\xi/dr$ starts at $c$.

With dots denoting derivatives in $h$,
\[
 \begin{aligned}
  h(v-1)\dot g&=2h(1-g)-gv,\\
  Y&=\frac{2(v-1)\dot g}{v^3}=\frac{4(1-g)}{v^3}-\frac{2g}{hv^2},\\
  (2-g)h\dot Y&=(2-g)4(1-g)/v^3-(5+4gh/v)Y .                       \tag{4}
 \end{aligned}
\]
The last equality follows by differentiating the second. The forcing is positive and at most $8/27=5c$, since $(1-g)/(3-g)^3$ decreases. Thus $0<Y\le c$ by scalar comparison. In particular $\dot g\le c\,27/4=2/5$ since $v^3/(v-1)$ increases with $v$. Hence $g\le2h/5$.

For $h\in[0,2]$ a subsolution in (4) is $c(1-h/2)$. Indeed it suffices to check
\[
  (2-g)4(1-g)/v^3\ge c[5-(7-g)h/2+4gh(1-h/2)/v].
\]
The left decreases in $g$ and the right increases. Substitute $g=2h/5$, then multiply the difference by $v^3$. The resulting polynomial is
\[
      4h-\frac{16}5h^2+\frac{3712}{3375}h^3-\frac{896}{5625}h^4+\frac{704}{84375}h^5.
\] Thus it is at least $h(4-3.2h+.77h^2)\ge0$. All comparisons through $h=0$ are valid by continuity: in any open interval of violation the derivative of the difference points in the wrong direction to start the violation. For $h\ge2$ positivity suffices; $r\ge3h/2$ now proves (3).

**Median estimates.** Write $G_x,f_x$ for the CDF and density of $\mathrm{Gamma}(x,1)$, and put
\[
  W=\frac{G_x(x)-1/2}{f_x(x)}=\frac12\int_0^\infty e^{-s}\xi(s/x)\,ds . \tag{5}
\]
Indeed, dividing the variable by $x$ and taking its logarithm gives density $x f_x(x)\exp[-x(e^t-1-t)]$. Take the difference of the two half-line integrals. Thus $1/3<W\le1/3+4/(135x)$ by (3). For $x\ge1$, $0\le s<x$, set
\[
  I(s)=\frac{G_x(x)-G_x(x-s)}{f_x(x)}
      =\int_0^s e^v(1-v/x)^{x-1}\,dv .
\]
At $s=x(1-e^{-1/(3x)})$ we have $I(s)\le x(e^{s/x}-1)\le1/3$ by $\log(1-v/x)\le-v/x$ and $1-e^{-u}\le\log(1+u)$ for $u\ge0$. At $s=1/3$ the exponent $v+(x-1)\log(1-v/x)$ is at least $(v-v^2/2)/x$ since $\log(1-a)\ge-a-a^2/(2(1-a))$ and $x-1\le x-v$. Thus $I(1/3)\ge1/3+4/(81x)>W$. This recovers the indicated Chen–Rubin and Berg–Pedersen median bounds by taking $n=2x$, without invoking them as external assumptions.

**Using these estimates in the rank argument.** With the notation of the main manuscript §2 and $z=u^2$, (3) of this supplement gives
\[
              i!c\ge h_i\ge i!c[1-(2/3)(i+1)z].
\]
For $0<z\le1/4$ use $h_0\ge5c/6,\ h_1\ge2c/3,\ h_2\ge c$. The lower bound for $(\beta-1/3)/z$ becomes $c[(5/6)(11/12)+4/3]-1/9>0$, and $\beta_z$ has the stronger lower bound $2c-(13/12)c-(1/3+c/4)/3>-.086$. Thus all subsequent constants stand. For $W_z=h_1$ and $z(h_1)_z=h_2-2h_1$, use dominated convergence for $W$ and change the integration variable to $zs$ in $h_1$, so no bound on $\xi''$ is required.
