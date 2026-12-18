# Rank selection and the spherical comparisons for the finite-dimensional symmetric Gaussian profile

## Scope

Use probability perimeter throughout: in Gaussian space this integrates the standard Gaussian density against Euclidean boundary area; on a sphere divide by its total area. For $k\ge1$ let $\rho_k,F_k,R_k$ be the density, CDF and quantile of the $\chi_k$ radius, respectively,
\[
 \rho_k(r)=\frac{2^{1-k/2}}{\Gamma(k/2)}r^{k-1}e^{-r^2/2},
 \qquad j_k=\rho_k\circ R_k .
\]
Real ranks are used only for scalar comparisons. For Gaussian mass $a\in(0,1)$ put $m=\max(a,1-a)$, and write
\[
 B_n(m)=\min_{1\le k\le n}j_k(m),\qquad C(m)=\inf_{k\ge1}j_k(m)
\]
with **integer** ranks. We will prove:

1. Every centrally symmetric set of Gaussian mass $a$ in any finite dimension has probability perimeter at least $C(m)$. This is the dimension-free lower bound of Sihan Chen, [*The dimension-free symmetric Gaussian isoperimetric profile: finite attainment and critical rank*](https://hexagonmath.org/pdf/2611.00518v1), Theorem 1.1. We include a derivation directly from Viana's theorem, so no unproved transfer from the varying-dimensional problem is required.
2. For consecutive ranks $k,k+1$ the unique crossing $\tau_k$ of $j_k,j_{k+1}$ lies strictly between $1/2$ and $1$, and $\tau_k$ strictly decreases to $1/2$. Each rank occurs. In particular, for $n\ge3$,
   \[
      \beta_n:=\tau_n<.630,\quad
      B_n=C\ \text{on }[\beta_n,1),\qquad
      B_n=j_n\ \text{on }[1/2,\beta_n].
   \]
   In the second interval rank $n$ is the unique minimizing rank among those at most $n$.
3. On the sphere $S^{2n-1}(\sqrt{2n})$, $n\ge3$, the least probability perimeter at half volume among antipodally invariant sets is the perimeter of the balanced split, given by comparing the Euclidean norms of the two $n$-dimensional blocks.
4. For the $\chi_n^2$ median $t_n$ one has $n-2/3<t_n<n\exp(-2/(3n))$ for $n\ge2$.

Thus only the **lower** bound by $j_n$ on the central mass interval remains after these comparisons for $n\ge3$. Cylinders and their complements immediately give the upper bound $B_n$. The arguments here alone do not settle that central interval or classify Gaussian minimizers. Decimal constants are rational.

## 1. The dimension-free estimate

We use C. Viana, [*Isoperimetry and volume preserving stability in real projective spaces*](https://arxiv.org/pdf/1907.09445), Corollary 1.3 and §4.1, including the finite-perimeter formulation. The normalized isoperimetric problem on projective space is the antipodally invariant problem on its covering sphere, since division by two cancels from the normalized quantities. After rescaling to radius $\sqrt N$, Viana's minimizers at any mass $b\in(0,1)$ are thresholds of squared block norm. By swapping the blocks we may take a sublevel threshold. For the first block of dimension $k$ write $l=N-k$ and put $T=(X_1^2+\dots+X_k^2)/N$ on this sphere. Its density $f$ is $\operatorname{Beta}(k/2,l/2)$ and $|\nabla_S T|=2\sqrt{T(1-T)/N}$. By coarea the minimum perimeter is the least of
\[
        J_{N,k}(b)=2\sqrt{t(1-t)/N}\,f(t),\qquad 1\le k<N,             \tag{1}
\]
where $t$ is the $b$-quantile of $T$.

**Projection.** Fix a symmetric set $E\subset\mathbb R^n$ of finite Gaussian perimeter. Take its preimage on $S^{N-1}(\sqrt N)$ by coordinate projection, $N>n+2$. In the chart
\[
   (x,\theta)\longmapsto(x,\sqrt{N-|x|^2}\,\theta),\quad
        |x|<\sqrt N,\quad \theta\in S^{N-n-1}(1),
\]
the metric is block diagonal with inverse first block $I-xx^{\mathsf T}/N$. The probability element is uniform probability in $\theta$ times
\[
   \rho_{N,n}(x)\,dx
     =\frac{\Gamma(N/2)(\pi N)^{-n/2}}{\Gamma((N-n)/2)}
       (1-|x|^2/N)_+^{(N-n-2)/2}\,dx.
\]
Thus the probability perimeter of this preimage is
\[
   \int_{|x|<\sqrt N}\rho_{N,n}(x)
             \sqrt{1-(x\cdot\nu_E)^2/N}\ d|D{\bf1}_E|(x).
\]
Indeed $E$ has ordinary BV locally. Its indicator pulled back in the chart has just the $x$-derivative tensored with the angular measure: take the covector norm in the inverse metric and multiply by the volume density. This follows also patchwise from the divergence definition of perimeter. The missing axis of codimension $N-n$ adds no perimeter, since cutting off in an $\epsilon$-tube costs $O(\epsilon^{N-n-1})$ in total variation. The ratio of $\rho_{N,n}$ to the standard Gaussian density tends pointwise to one and is bounded by $C_n\exp((n+2)/2)$ by the gamma ratio and $\log(1-v)\le-v$. Dominated convergence gives both convergence of the lifted masses $a_N$ to $a$ and convergence of the lifted perimeters to $P_\gamma(E)$.

**Varying masses and ranks.** Pass to a subsequence along which the least expression in (1) at $a_N$ approaches its lower limit. Further extract so either $k$ is fixed, $l$ is fixed, or both diverge. In the first case $NT$ converges in law to $\chi_k^2$ by the ratio of independent chi-squares; its density converges locally uniformly on $(0,\infty)$ by the beta formula and gamma ratio. Its $a_N$-quantile tends to $R_k(a)^2$, giving the limit $j_k(a)$. Swapping gives $j_l(1-a)$ in the second case.

If both ranks diverge, put $p=k/N$, $s=\sqrt{2kl/N^3}$, $z=\Phi^{-1}(a)$, with $\Phi$ the standard normal CDF. For independent $\chi^2$ variables $U,V$ of degrees $k,l$, respectively,
\[
 \frac{T-p}s \ \stackrel{\rm law}=
 \frac{\sqrt{l/N}(U-k)/\sqrt{2k}-\sqrt{k/N}(V-l)/\sqrt{2l}}
      {(U+V)/N}.
\]
The numerator converges to a standard normal by the independent CLT and subsequential limits of the coefficients whose squares sum to one. The denominator tends to one in probability. Therefore $t=p+(z+o(1))s$, even if $p$ approaches zero or one. At $t=p$ the perimeter expression (1) equals
$\exp[\mathcal R(N/2)-\mathcal R(k/2)-\mathcal R(l/2)]/\sqrt\pi\to1/\sqrt\pi$,
where
\[
 \mathcal R(x)=\log\Gamma(x)-(x-1/2)\log x+x-\tfrac12\log(2\pi)
\]
is the Stirling remainder. The log ratio at $t$ versus $p$ is
\[
       \tfrac{k-1}2\log(t/p)+\tfrac{l-1}2\log((1-t)/(1-p))
                \ \longrightarrow\ -z^2/2 .
\]
Indeed the relative deviations are $O(k^{-1/2}),O(l^{-1/2})$, the linear terms with weights $k,l$ cancel, and the total cubic remainder is $o(1)$. The resulting limit $e^{-z^2/2}/\sqrt\pi$ equals $\lim_{k\to\infty}j_k(a)$ by the same CLT and Stirling applied to the $\chi_k$ density at squared radius $k+(z+o(1))\sqrt{2k}$. Hence this limit too is at least the infimum over finite ranks. This version does not require minimizer rank pinching or a separate spherical continuity estimate at $a=1/2$.

Lastly $j_k(1-m)>j_k(m)$ for $1/2<m<1$. For $k=1$ this is immediate from strict decrease. For $k\ge2$ their difference vanishes at both endpoints of $[1/2,1]$. At any nonpositive interior minimum its second derivative would be negative by
\[
    j_k''=-[1+(k-1)/R_k^2]/j_k
\]
and strict increase of $R_k$. This rules out a negative minimum and then interior equality. Taking the lower limit in the lift proves the first claim, without restricting $k$ by $n$.

## 2. Crossing of chi quantile densities

**Single crossing.** For $1\le k<l$ there is a unique mass at which $j_k=j_l$. The smaller rank has larger density before the crossing and smaller density after it. To prove this consider
\[
                   h(a)=R_l(a)-R_k(a)>0.
\]
The strict sign follows from independent gamma increments. The gap tends to zero at either endpoint: for any $\epsilon>0$, the ratio $\rho_l(y+\epsilon)/\rho_k(y)$ tends to zero at infinity, whence $1-F_l(y+\epsilon)<1-F_k(y)$ eventually.

At a stationary point of the gap set $x=R_k(a)$ and $t=h(a)$. Then $H(y)=F_l(y+t)-F_k(y)$ satisfies $H(x)=H'(x)=0$, while $H(0)>0$ and $H(\infty)=0$ from above. The logarithmic derivative of $q(y)=\rho_l(y+t)/\rho_k(y)$ is
\[
                    \frac{l-1}{y+t}-\frac{k-1}y-t.
\]
After multiplication by $y(y+t)$ its sign is that of a concave quadratic negative at infinity and nonpositive at zero. Thus $q$ can only decrease, increase, decrease, possibly with an empty phase. A root $q=1$ on the initial decreasing part makes $H>0$ there by integration from zero; a root on the final decreasing part also has $H>0$ by integration from infinity. This excludes the piece endpoints as well. Therefore $q'(x)>0$, $H''(x)>0$ and implicit differentiation of $F_l(y+h(F_k(y)))=F_k(y)$ gives $h''(a)<0$. All critical points are strict nondegenerate maxima, so there is exactly one. Use $h'=1/j_l-1/j_k$ to conclude.

**Moving the rank.** Use $u=k^{-1/2}$, $z=u^2$, $t=\sqrt\pi(m-1/2)$ and
\[
              D(u,t)=\sqrt\pi\,j_k(m),\qquad
              Z(u,t)=R_k(m)-1/u .
\]
We exhibit a strictly increasing $\theta(u)$ for $0<u\le1/2$ with
\[
      D_u(u,\theta(u))=0,\quad D_{ut}(u,\theta(u))<0,\quad
      D_{uu}(u,\theta(u))>0 .                                       \tag{2}
\]
Granting this, $D_u(u,t)\ge0$ for $t<\theta(u)$ and $D_u(u,t)\le0$ for $t>\theta(u)$. Indeed $D(u+\epsilon,t)-D(u,t)$ crosses from positive to negative precisely once. At masses sufficiently close on the two sides of $\theta(u)$ its signs are fixed by (2) for small $\epsilon>0$. Passing to the limit gives the claimed weak signs elsewhere. Here one may use nearby real ranks even below four. Thus at $t=\theta(u)$, the function $D(\cdot,t)$ has a global minimum at $u$ over $(0,1/2]$, strict by the local second derivative and the weak derivative signs on either side. This includes the one-sided case $u=1/2$.

**Baseline data.** Instead of the median, work at the radius $\sqrt k$ corresponding to the mean of $\chi_k^2$. Write
\[
 b=\sqrt\pi(F_k(\sqrt k)-1/2),\quad A=D(u,b),\quad
 L=-(d\log A/du)/u,\quad \beta=b'(u)/A,\quad \varepsilon=\beta-L .
\]
For $0<z\le1/4$, $\log A=-\mathcal R(x)$ at $x=1/(2z)$. The [Binet integral](https://dlmf.nist.gov/5.9.E10_2) gives
\[
 L=4\int_0^\infty s e^{-s}\frac{B(2zs)}{2zs}\,ds,\qquad
 B(t)=1/(e^t-1)-1/t+1/2.
\]
By the [partial fractions for coth](https://dlmf.nist.gov/4.36.E3), $B(t)/t$ decreases and is between $1/12-t^2/720$ and $1/12$. Thus
\[
 .95<A\le1,\qquad .325\le1/3-(2/15)z^2\le L\le1/3,\qquad L_z\le0 .
\]
For the $A$ bound integrate from $u=0$.

Let $\xi(r)$ denote the inverse-branch sum in C. Berg and H. L. Pedersen, [*The Chen–Rubin conjecture in a continuous setting*](https://archive.intlpress.com/site/pub/files/_fulltext/journals/maa/2006/0013/0001/MAA-2006-0013-0001-a004.pdf), at their argument $1+r$ (equation 7, Propositions 3.1–3.3 and 5.8, appendix). Namely, with $t_-<0<t_+$ solving $e^t-1-t=r$,
\[
        \xi(r)=1/(1-e^{t_-})-1/(e^{t_+}-1).
\]
Writing the gamma variable divided by $x$ in log coordinates and taking the difference of its two half-line integrals gives
\[
 b=A u W,\quad W=\tfrac12\int_0^\infty e^{-s}\xi(2zs)\,ds=1/3+z h_0,
 \quad h_i=\int_0^\infty s^i e^{-s}\xi'(2zs)\,ds .
\]
Here the logged variable has density $A\exp[-x(e^t-1-t)]/(2u\sqrt\pi)$. We use
\[
     0<h_i\le i!c,\qquad h_0>.84c,\quad h_1>.62c,\quad h_2>.8c,
                   \qquad c=8/135.                                 \tag{3}
\]
For clarity, the cited source gives $\xi(0)=2/3$, $\xi'(0)=c$, $\xi''(0)/c=-2/21$ and concavity on this range. Its positive integral representation, after differentiating and dividing by the value at zero, yields
\[
 \frac{\xi'(r)}c=\mathbb E\left[\frac{e^r}{(1+V(e^r-1))^2}\right],
\]
where $V=e/(e+w)$ and $w>0$ has probability density proportional to $e w h'(w)/(e+w)^2$ with $h$ the source's mixing function. Differentiation at zero gives $1-2\mathbb EV=-2/21$. Jensen gives the lower bound
\[
    [\cosh(r/2)+(2/21)\sinh(r/2)]^{-2}
       \ge \exp[-(2/21)r-r^2/4]
\]
by $\log\cosh v\le v^2/2$ and $\tanh v\le v$ for $v\ge0$. Jensen in the normalized gamma integral gives
$h_i\ge i!c\exp[-(4/21)(i+1)z-(i+1)(i+2)z^2]$, proving (3).

Differentiation and integration by parts yield $W_z=h_1$, $z(h_1)_z=h_2-2h_1$ (one can also change variable to $zs$ before differentiating $h_1$). Thus
\[
 \beta=(1-zL)W+2z h_1,\qquad
 \beta_z=2h_2-(1+zL)h_1-(L+zL_z)W .
\]
The following rounded inequalities all have slack:
\[
     1/3<\beta\le1/3+.0695z,\quad 0<\varepsilon<.103z,\quad
                      \beta_z\ge-.086 .
\]
Indeed $(\beta-1/3)/z$ lies between $c(.84\cdot11/12+1.24)-1/9$ and $3c-.325/3$; $\varepsilon/z\le.0695+(2/15)z$. For $\beta_z$ use $1.6c-(13/12)c-(1/3+c/4)/3>-.086$.

**Evolution off the baseline.** The exact equations are
\[
           Z_t=1/D,\qquad D_t=Q(u,Z)=-2Z+u(Z^2-1)/(1+uZ).
\]
At the baseline $Z=0$, $D=A$, $D_t=-u$. The partial derivatives at fixed $t$, evaluated there by chain rule along $b$, are
\[
 \begin{aligned}
  Z_u&=-\beta,\qquad D_u=Au\varepsilon,\qquad
  D_{ut}=-\Omega,\qquad \Omega=1-(2-z)\beta>1/3,\\
  Z_{uu}&=-2u\beta_z+u\varepsilon\beta,\\
  D_{uu}&=A[(1-zL)\varepsilon+2z(\beta_z-L_z)+\Omega\beta]
                      >.95(1/9-.043)>.064 .
 \end{aligned}
\]
On $b\le t\le b+.31u^3$ one has $D>.92$ and $0\le Z\le.34u^3$. Indeed until a first contact with $.92$, $Z\le(.31/.92)u^3$ and $D_t\ge-u-2Z$. Integration with $A>.95$, $u\le.5$ precludes contact.

Continue until the first zero of $D_u$ or the right endpoint, whichever is earlier, requiring simultaneously $D_{ut}<-1/3$ and $D_{uu}>0$ up to a possible first failure. Thus $0\le D_u\le.103u^3$ and by twice differentiating $Z_t=1/D$,
\[
 \begin{aligned}
   \beta\le-Z_u&\le\beta+.31\cdot.103u^6/.92^2 <1/3+.072z<.352,\\
   Z_{uu}&\le-2u\beta_z+u\varepsilon\beta
                        +.31\cdot2\cdot.103^2u^9/.92^3<.183u.
 \end{aligned}
\]
Using $Q_u=-(1-Z^2)/(1+uZ)^2$, $Q_Z=-1-(1-z)/(1+uZ)^2$,
\[
    D_{ut}\le-1+Z^2+2uZ+(2-z)(1/3+.072z)<-1/3,
\]
since $Z^2+2uZ\le(.34^2/16+.68/4)z$. Also
\[
   D_{uut}=Q_{uu}+2Q_{uZ}Z_u+Q_{ZZ}Z_u^2+Q_Z Z_{uu}
       \ge-4(Z+u)\cdot.352-2\cdot.183u>-1.9u .
\]
Here $Q_{uu}=2Z(1-Z^2)/(1+uZ)^3\ge0$, $Q_{uZ}=2(Z+u)/(1+uZ)^3$, $Q_{ZZ}=2u(1-z)/(1+uZ)^3\ge0$. Hence $D_{uu}>.064-1.9\cdot.31u^4>0$. Both maintained inequalities are strict, so the only possible stopping point before the right endpoint is the first zero. Since $D_u$ starts positive but below $.103u^3$, it reaches zero strictly before $b+.31u^3$. The implicit function theorem and strict negativity of $D_{ut}$ up to and including the zero give a smooth first root $\theta$ with $\theta'=-D_{uu}/D_{ut}>0$. This proves (2).

**Endpoint separations.** At $k=4$,
\[
    1/2+\theta(1/2)/\sqrt\pi<1-3e^{-2}+.31/(8\sqrt\pi)<.616.
\]
For small ranks the following elementary bounds suffice. In each row the $\chi$ quantile lies between $r$ and $r+.00002$ and the displayed bounds contain the entire range of densities between those radii (decreasing above $\sqrt{k-1}$).
\[
 \begin{array}{c|ccc}
 m&k&r&\text{bounds for }j_k(m)\\\hline
 .670&1&.97410&(.49645,.49649)\\
 .670&2&1.48906&(.49137,.49141)\\
 .670&3&1.85192&(.49253,.49257)\\
 .630&2&1.41013&(.52174,.52177)\\
 .630&3&1.77303&(.52086,.52090)\\
 .630&4&2.06772&(.52122,.52126)\\
 .616&3&1.74638&(.52959,.52962)\\
 .616&4&2.04108&(.52954,.52957)
 \end{array}
\]
For direct arithmetic verification put $c_k=\sqrt{2/\pi},1,\sqrt{2/\pi},1/2$ respectively, with $.79788455<\sqrt{2/\pi}<.79788457$. Lower and upper bounds for $F_k(r)$ are
$c_k r^k\sum_{i=0}^d(-r^2/2)^i/[i!(k+2i)]$ for $d=17,18$ respectively, and those for $\rho_k$ are $c_k r^{k-1}$ times the sums without the divisor $k+2i$. The signs follow from the integrated Taylor remainder throughout the positive axis. In the table $F_k(r)<m-.000002$ and $F_k(r+.00002)>m+.000002$.

Therefore
\[
      \tau_1>.670>\tau_2>.630>\tau_3>.616>
               1/2+\theta(1/2)/\sqrt\pi>\tau_4 .
\]
For every $k\ge5$, the unique winner among ranks $\ge4$ at $1/2+\theta(k^{-1/2})/\sqrt\pi$ is $k$, so $\tau_{k-1}$ exceeds this mass and $\tau_k$ lies below it. All $\tau_k$ exceed $1/2$, using also the next rank's witness. Since $b+.31u^3\to0$, $\tau_k\to1/2$. Chaining the strict pairwise signs proves every rank assertion in the introduction, including the equality with the infimum above $\beta_n$.

## 3. The balanced projective comparison at half mass

We need a scalar beta-median bound. For $a\ge1/2$, $b\ge a+1/2$, $s=a+b$, the median $t$ of $\operatorname{Beta}(a,b)$ satisfies
\[
                 \frac{a-1/3}{s-2/3}<t\le\frac{a-1/4}{s-1/2}.        \tag{4}
\]
The upper bound includes equality for $(a,b)=(1/2,1)$. We give the argument directly; the lower bound is of Kerman type (see also Lyon, [arXiv:2610.39202](https://arxiv.org/abs/2610.39202), Theorem 5).

Fix $c\in\{1/4,1/3\}$. If $X,Y$ are independent unit-rate gamma variables of shapes $a,b$, then $t\le(a-c)/(s-2c)$ iff
$\Pr[X/(a-c)<Y/(b-c)]\ge1/2$.
Write $r=a-c>0$, $d=b-a>0$. The log of $X/(a-c)$ has density proportional to $\exp[-r U(x)+cx]$, $U(x)=e^x-1-x$; the corresponding log of $Y/(b-c)$ replaces $r$ by $r+d$. For $u>0$ let $x_-<0<x_+$ denote the inverse values of $U$ and put
\[
    w_\pm(u)=\exp(cx_\pm)/|\exp(x_\pm)-1|,\quad
    W=w_-+w_+,\quad D=w_--w_+ .
\]
Pair the two deviances $u>v$ and swap their assignments. Whichever variable has the larger deviance lies to the left of the other iff it is on the negative branch. Hence the sign of twice the probability minus one is the sign of
\[
 \int_0^\infty D(u)e^{-ru}K_{r,d}(u)\,du,\qquad
 K_{r,d}(u)=\int_0^u W(v)e^{-rv}(e^{-dv}-e^{-du})\,dv .
\]
Absolute convergence follows from the original probability integrals.

Write $z=(x_+-x_-)/2$, increasing from zero to infinity. Then $e^{x_\pm}=z(\coth z\pm1)$, and cancellation gives
\[
   D>0\quad\Longleftrightarrow\quad
      2z\cosh((1-c)z)>\sinh((1+c)z)+\sinh((1-c)z).
\]
For $c=1/3$, putting $z=3y$ gives $6y\cosh(2y)-\sinh(4y)-\sinh(2y)<0$: coefficients at $y,y^3$ vanish and the higher odd ones are negative by $6(2k+1)<4\cdot4^k+2$ for $k\ge2$. This proves the strict lower bound. For $c=1/4$ write $z=4y$. The coefficient at $y^{2k+1}$ times $(2k+1)!$ in $8y\cosh(3y)-\sinh(5y)-\sinh(3y)$ is
\[
                3^{2k}[8(2k+1)-3-5(5/3)^{2k}].
\]
It vanishes at $k=0$, is positive at $k=1$, and is negative for all $k\ge2$. Dividing by $y^3$ gives a strictly decreasing series from a positive value to negative infinity. Thus $D$ changes sign just once from positive to negative.

For $c=1/4$ compare to $(a,b)=(1/2,1)$, i.e. $r_0=1/4,d_0=1/2$. Its median is $1/4=(a-c)/(s-2c)$, so the sign integral vanishes. For $r\ge r_0,d\ge d_0$ the kernel ratio
\[
               e^{-(r-r_0)u} K_{r,d}(u)/K_{r_0,d_0}(u)
\]
is nonincreasing in $u$. Indeed $K'_{r,d}(u)=de^{-du}\int_0^u W(v)e^{-rv}\,dv$, and the derivative ratio is nonincreasing since the ratio of integrals is a running weighted mean of $e^{-(r-r_0)v}$. Integrate from zero to express the ratio of the $K$'s as another running weighted mean. Multiplying the zero sign integral by the nonincreasing ratio favors the positive part and proves the upper bound in (4).

**Projective consequence.** In (1), put $N=2n$, $k+l=N$, $a=k/2<b=l/2$, so $s=n$. Then $b-a\ge1$ and (4) applies. The rank-dependent factor at the median is $\exp(\ell(t))/\mathrm B(a,b)$, where
\[
  \ell(t)=(a-1/2)\log t+(b-1/2)\log(1-t).
\]
For $p_z=(a-z)/(s-2z)$,
\[
     \frac{d\ell(p_z)}{dz}
       =\frac{(1/2-z)(b-a)^2}{(s-2z)(a-z)(b-z)} .
\]
By (4), integrating to $1/4$ gives $\ell(t)-\ell(p_0)\ge (3/32)(b-a)^2/(s a b)$. At the mean $p_0$ the log ratio to the equal split is $-\mathcal R(a)-\mathcal R(b)+2\mathcal R(s/2)$. The function $1/(12x)-\mathcal R(x)$ is strictly convex: its second derivative $1/(6x^3)+1/x+1/(2x^2)-\Psi'(x)$ is positive by integrating $u/(1-e^{-u})<1+u/2+u^2/12$ against $e^{-xu}$, using the ordinary trigamma series for $\Psi'$ and the bound on $B$ above. Thus the log difference at $p_0$ exceeds $-(b-a)^2/(12s a b)$, and
\[
     \log\frac{J_{2n,k}(1/2)}{J_{2n,n}(1/2)}
                       > \frac{(b-a)^2}{96s a b}.
\]
Swapping the ranks covers $k>n$. This proves the balanced half-volume spherical comparison.

## 4. Median and remainder input for the finite lift

For $n\ge2$, the bounds $n-2/3<t_n<n\exp(-2/(3n))$ are the Chen–Rubin lower bound and the Berg–Pedersen upper bound on the gamma median (shape $n/2$ and scale two). We need neither strict rank monotonicity of medians nor a median asymptotic expansion. The remainder estimates used by the lift,
\[
  0<\frac1{12x}-\mathcal R(x)<\frac1{360x^3},\qquad
  \frac1{12x}-\mathcal R(x)\ \text{decreasing},
\]
follow by the convexity just proved, the limit zero at infinity and the Stirling bounds, or by integrating the two estimates for $B(t)$ under Binet's formula.

**Dependencies.** The separate elementary special-function supplement gives an alternative to the use of Berg–Pedersen, Chen–Rubin and the Binet and coth partial-fraction inputs here. Its inverse-branch lower estimates differ slightly from (3); the resulting inequalities for $\beta,\beta_z$ are at least as strong. The main proof above uses the source-based derivation of (3). Neither the spherical argument nor the rank diagram depends on classifying Gaussian equality cases.
