# Optional direct treatment of dimensions one and two

The two-dimensional problem is already treated by E. Milman, [*The symmetric Gaussian isoperimetric problem in the plane*](https://arxiv.org/abs/2611.12456), which also addresses all minimizers. This note gives a direct route to the **value** using the same geometric strategy as in higher dimensions, without relying on the preprint. It is a supplementary argument, not a priority claim or a replacement classification.

## Dimension one

A symmetric set reduces via $F_1(|X|)$ to a subset of $(0,1)$ with uniform mass. Each interior transition at coordinate $w$ contributes $j_1(w)$ to its probability perimeter. This follows by the one-dimensional BV decomposition into intervals and reflection. Since $j_1$ decreases and is positive on $[0,c]$ for each $c<1$, finite perimeter and nontrivial mass ensure a first transition $w$. Its initial interval is shorter than or equal to the mass of its color, hence $w\le m=\max(a,1-a)$. The perimeter is therefore at least $j_1(m)$, attained by the interval of that mass or its complement.

## Dimension two: removal of the exceptional origin

A symmetric perimeter minimizer $E$ of fixed nontrivial mass has no boundary at the origin. To see this, take a smooth odd vector field compactly supported off the origin whose flow changes the mass to first order. Such a field exists by the first variation of volume, since the perimeter measure is nonzero and has no atom at the origin; antisymmetrizing the field preserves its pairing with the odd normal. The flow can repair a sufficiently small mass change made inside a small origin-centered disk, with perimeter cost bounded by a fixed constant times the absolute mass change. Indeed the flow support is disjoint from the edited disk, and compact smooth deformations change weighted area there by $O(|s|)$ in the flow parameter $s$.

Write $g(r)=(2\pi)^{-1}e^{-r^2/2}$. For a.e. sufficiently small $r$ the trace on the circle $C_r$ exists from either side, the perimeter gives it zero mass and the slice has finite perimeter on the circle. Filling or emptying the disk $B_r$ and correcting the mass as above gives
\[
  P_\gamma(E;B_r)\le g(r)\min\{|C_r\cap E|,|C_r\setminus E|\}+O(r^2)
                      \le \pi r g(r)+O(r^2),
\]
with circle lengths on the right. If the trace is constant choose the matching color, writing $D$ for the changed planar region. There is no seam, so
\[
   g(r)P_{\rm Eucl}(D)\le P_\gamma(E;B_r)\le C|D|.
\]
Since $P_{\rm Eucl}(D)\ge2|D|/r$ by integrating the divergence of $X$, this forces $|D|=0$ for small $r$. Otherwise almost every sufficiently small circle has nonconstant trace, hence at least four transitions by antipodal invariance. Coarea on the reduced boundary gives
\[
             P_\gamma(E;B_r)\ge4\int_0^r g(s)\,ds\ge4r g(r),
\]
a contradiction. Thus a whole neighborhood of the origin agrees a.e. with one constant color. Away from the origin the ordinary paired local variations give the same local perimeter regularity used in the higher-dimensional argument. No singular set remains in the plane.

## Applying the affine reduction in dimension two

Use the rank comparisons and the same normalized perimeter and scalar multiplier conventions as in the higher-dimensional affine-contact proof. By the crossing diagram $\beta_2=\tau_2<.670$. Use $\ell(m)=.67-m$ instead of $.64-m$. The exterior quotient at radius $r_b$ solving $r_b-1/r_b=b$ is
\[
        A_2(b)=\frac{\rho_2(r_b)}{1-F_2(r_b)}=r_b,\qquad A_2'(b)\ge1/2
\]
by the exact Rayleigh tail. Thus $\ell(m)/(1-m)\le.34<1/2$ suffices in the same contradiction. The geometric contact and convexity arguments use no positive-dimensional singular capacity issue after the origin removal. If a smooth interior contact had zero multiplier it would contradict strict concavity of the profile and symmetry about half volume (the strictly negative second derivative of smooth upper supports suffices). At half volume, the zero multiplier is covered by the comparison below without any sign hypothesis on the support function.

It remains to exclude a stationary stable half-volume set with $P\le j_2(1/2)$,
\[
 u=X\cdot\nu,\qquad
 0<b\le \frac{2\log 2-1}{\sqrt{2\log 2}},\qquad \langle u\rangle>0,
\]
or $b=0$ without the last condition. The first variation and the centered negative-part test in the lift argument with $d=1$ give for $t=|X|^2$
\[
 \langle 2(t-u^2)f'(t)+(1-t-bu)f(t)\rangle=0,\qquad
 \langle u_-^2\rangle\le b^2/16
\]
(the second estimate needed only for $b>0$). Here brackets denote normalized Gaussian boundary area.

## The single positive lift

Use the finite lift to $S^3(2)$ with the **increasing** radius map. Since $\sin^2\phi$ is uniform and $\chi_2^2$ exponential of rate $1/2$, we have $\sin^2\phi=1-e^{-t/2}$. The radial stretch $L$ and squared angular stretch $B^2$ are exactly
\[
  v(t)=L^2=\frac{e^{t/2}-1}{t}=\tfrac12\int_0^1e^{st/2}ds,\qquad
  B^2=\frac{t}{4(1-e^{-t/2})}.
\]
The balanced split has probability perimeter $J_*=1/2$ by (1) of the rank manuscript; the beta comparison there applies also at $N=4$ and Viana's theorem includes this case. Set
\[
 H=L(1)<.806,\qquad A=\frac{J_*}{j_2(1/2)}=\frac1{\sqrt{2\log 2}}>.849,
 \quad f(t)=\frac{L-H}{t-1},\quad G=\frac{B^2-L^2}{2L}+2tf'(t).
\]
All removable values are taken by continuity. The lift tangent bound and stationarity give
\[
               J_*/P\le H-b\langle u f\rangle+\langle(1-u^2/t)G\rangle. \tag{1}
\]

**Pointwise cost.** We prove $G<.03$ on $t\ge0$. Log convexity of $L$ and $1/8\le L'/L\le1/4$ follow from the integral for $v$. Thus
\[
  L\ge(1+t/8)/\sqrt2,\quad L''\ge1/(64\sqrt2),\quad
  f\ge .098+.005t .
\]
In fact $f(0)=H-1/\sqrt2>.098$ and $f'(t)=\int_0^1 s L''(1+s(t-1))\,ds$. By $\coth w\le1/w+w/3$, $B^2\le1/2+t/8+t^2/96$. Using $2tv'=1+(t-2)v$ to eliminate $v'$ gives
\[
  2LG=B^2+\frac{t-1-(3t-1)v+2t H^2}{(t-1)^2}-2t f^2 .
\]
Write $a_j=1/[2^{j+1}(j+1)!]$, so $v=\sum a_j t^j$. The numerator of the fraction vanishes to order at least two at $1$. Subtracting the tangent there term by term, the quotient equals
\[
        -\sum_{j\ge2}(3a_{j-1}-a_j)\sum_{i=0}^{j-2}(j-1-i)t^i .
\]
Every summand is nonpositive. Keeping $2\le j\le6$ and using the preceding elementary bounds gives
\[
       2L(G-.03)\le -.042+.023t-.0008t^2-.00093t^3<0.
\]
For example the degree zero through three upper coefficients before rounding are below $-.04239,.02296,-.000805,-.000936$, and the fourth is negative. The final strict inequality follows by bounding $t^2,t^3$ below by their tangents at $t=2.6$.

**Multiplier and tails.** We have $b^2<.108$. Let $M(s)=\langle e^{st/2}\rangle$. The same truncated exponential tests as in the higher-dimensional lift justify finite moments for $s<1$ and give
\[
   (1-s)M'=\tfrac12 M-\tfrac12\langle(bu+s u^2)e^{st/2}\rangle .
\]
For $0\le s<1$ use
\[
    -bu-su^2\le .1(1-s)t+\frac{b^2}{4(.1+.9s)}.
\]
Thus $.9(1-s)M'\le .635 M$, in particular $M(s)\le(1-s)^{-1}$. This justifies (1) since the stretches, $f,f'$ grow at most polynomially times $e^{t/4}$. Also
\[
  0\le f(t)=\int_0^1 L'(1+s(t-1))\,ds\le \frac H4\int_0^1 e^{st/4}\,ds
\]
by monotonicity of $L$ and $L'/L\le1/4$. Squaring and using the density of the average of two uniforms,
\[
 \langle f^2\rangle\le(H/4)^2\int_0^1\frac{4\min(s,1-s)}{1-s}ds
                    =(H/4)^2\,4\log2.
\]
Consequently $-b\langle u f\rangle\le b^2\|f\|_2/4<.01$ if $b>0$, and the term vanishes for $b=0$. The right side of (1) is below $.806+.01+.03=.846<A$. This contradiction completes the plane comparison, conditional only on the same affine-contact and lift preliminaries as for $n\ge3$, not on a plane-specific classification.
