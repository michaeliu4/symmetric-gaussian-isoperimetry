# R236. A single signed radial comparison across the remaining angular square

This is a geometric-kernel comparison in the T133 setting, not a new spatial or integrated exclusion. In R159 notation put
\[
 Y(s)=\int_{\mathbb R}(C+\tfrac\gamma2\operatorname{sgn}z)e^{-z^2/2-bz}
       [(1+asz)_+e^{-asz}]^{1/a^2}\,dz,
 \qquad \sigma^2+ba\sigma=1,\quad \sigma>0,
 \qquad d=\frac{-4Y'(\sigma)}{2\sigma+ba}.
\]
Use the Gaussian limit at \(a=0\). Let \(0\le a,b\le .38,\ c=1/\sqrt\pi\), and assume just
\[
 |\gamma-b|\le.0852b^3,\qquad
 1+b^2/6-.020b^4\le C/c\le1+b^2/6+.055b^4 ,
\]
as supplied by R179. No relationship between the real angular parameter a and pressure b is required.

Write \(B=\sqrt{1+\sigma^2},\ C_0=4+a^2b^2,\ v=(1+s^2)^{-1/2},\ w=1-Bv,\ k=(13a^2+11ab+9b^2)/4\). Then on the entire square
\[
 |Y(\sigma)-1|<.031,\qquad d>.75,\qquad
 |4(bY(\sigma)-\gamma)|<bd/4\quad(b>0).
\]
For all \(s\ge0\),
\[
 \boxed{\ 4(1-Y(s))\ \ge\
  4(1-Y(\sigma))+
 d\left[C_0w-k\left(w^2-\frac23w^3+\frac16w^4\right)\right].\ }       \tag{236.1}
\]
The value and first derivative match exactly at \(\sigma\); the inequality is strict at every other positive radius for \(a+b>0\). The quartic correction is the Taylor remainder \(((Bv)^4-4Bv+3)/6\), so its curvature vanishes toward the far-radius end. Equivalently the increment is
\[
 d(s^2+bas-1)
 \frac{C_0-kw(1-2w/3+w^2/6)}
 {(1+ab/(s+\sigma))\sqrt{1+s^2}(\sqrt{1+s^2}+B)} .
\]
This differs from R160 and is not asserted stronger everywhere. The R160 quadratic uses the separate V150 correction.

## 1. Mode displacement without an asymptotic expansion

Suppose \(a>0\), \(j=1/a^2\), and write \(\rho\) for the density proportional to \(r^j e^{-r^2/2}\) on the positive ray. At \(R=R(t)\) solving \(R-j/R=t\), let \(p(t)=\rho(R)\), \(M(t)=F(R)-1/2\) where F is the distribution function. Direct translation at \(R(b)=1/(a\sigma)\) gives \(Y(\sigma)=[C-\gamma M(b)]/p(b)\).

Write \(A_j=p(0)/c\). One has \(0\le\log A_j\le1/(12j)\). Indeed the two-step gamma recursion gives, at \(z=1/(j+1)\),
\[
 \log(A_j/A_{j+2})=1-\log(1+z)-(1/z-1)\operatorname{arctanh}z
 =\sum_{i\ge1}\frac{z^{2i}}{2i(2i+1)}
 \le \frac{1/j-1/(j+2)}{12}.
\]
Telescope; \(A_j\to1\) follows directly by integrating the translated profile at the mode below, dominated by \(e^{-r^2/2}\).

In the outward displacement variable \(r>0\), \(P(r)=\rho(\sqrt j+r)/p(0)=e^{-r^2/2}\psi(ar)^{1/a^2}\), \(\psi(u)=(1+u)_+e^{-u}\). Since \(P(r)\ge P(-r)\), \(M(0)\le0\). Moreover
\[
 \int_0^\infty (P(r)-e^{-r^2})\,dr
 =a\int_0^\infty\frac{r^2P(r)}{1+ar}
    e^{r^2}\!\int_r^\infty e^{-z^2}\,dz\,dr
 \le\frac a2\int_0^\infty \frac{-P'(r)}{2+ar}\,dr
 \le a/4 .
\]
For the identity integrate \((P e^{r^2})'=ar^2 P e^{r^2}/(1+ar)\); for the inequality use the elementary Mills bound \(1/(2r)\). Consequently \(-M(0)/c\le(A_j-1)/(2c)+A_j a/4\).

Now \(M'=p/(2-t/R),\ p'=-tM'\). On \(0\le t\le b\), \(2-t/R\ge1.8556\), so
\[
 1\le A_j<1.0123,\quad p/c\ge \exp(-.38^2/(2\cdot1.8556))>.96,\qquad .48<M'/c<.546.
\]
In particular \(|M(b)-M(0)|\le .546cb\) and
\[
 C-\gamma M(b)-p(b)
 =C-p(0)-\gamma M(0)+(b-\gamma)(M(b)-M(0))
       -\int_0^b (b-t)M'(t)\,dt.
\]
Divide by c. The result is between
\[
 (1/6-.020b^2-.546(.5+.0124))b^2-.0123>-.0291
\]
and
\[
 (1/6+.055b^2-.24+.546\cdot.0124)b^2+1.0124ab/4<.0281;
\]
for the upper bound use \(1-\gamma/(2c)-a\gamma/4>0\) on the term involving \(A_j-1\). This proves the bound on \(Z=Y(\sigma)\).

## 2. A short Stein lower envelope for the derivative

Put \(W=aX\), X of density \(\rho\), \(\epsilon=a^2,\ m=EW,\ u=1/\sigma\). Write
\[
 \tau(v)=\frac{E[(W-m)\mathbf 1_{W>v}]}{\epsilon\rho_W(v)},\quad
 T_0(v)=v/(1+v),\quad
 \mathcal Df=\epsilon f'-(v-1/v)f .
\]
The identities \(\mathcal D\tau=-v+m,\ \mathcal D T_0=-v+1+\epsilon T_0'\) yield
\((m-1)/\epsilon=E T_0'(W)\ge(1+\sqrt{1+\epsilon})^{-2}>.233\)
by Jensen and \(E W^2=1+\epsilon\). Furthermore
\[
 \mathcal D(T_0-\epsilon/4-\tau)/\epsilon
 =T_0'-E T_0'+(v-1/v)/4
\]
is centered and increasing: \((1+v)^3(1+v^2)\ge8v^2\), e.g. by \((1+v)^2\ge4v,\ 1+v^2\ge2v\). Integration on each upper interval against \(\rho_W\) gives \(\tau(v)\ge T_0(v)-\epsilon/4\).

For clarity R161's exact identity reads
\[
 d=4u\left[Z\frac{m-1}\epsilon
 + b(bZ-\gamma)\frac{u^2}{(1+u)^2(1+u^2)}
 +\frac\gamma a(\tau(u)-T_0(u))\right].
\]
Indeed the first z-moment at \(\sigma\) is \(Z(EX-R(b))+\gamma\tau(u)\); integrating the derivative of \(1+a\sigma z\) times the full kernel gives this moment as \((\gamma-bZ-a\sigma^2Y'(\sigma))/(1+\sigma^2)\), from which the identity follows. Therefore
\[
 d\ge4[.969(.233)-.38^2(.044)/8-.385(.38)/4]>.75.
\]
Since \(|bZ-\gamma|\le.044b\), the tilt assertion follows. These uniform estimates extend to \(a=0\) by continuity of Y and its derivative (rescale \(z\) to \(sz\) before differentiating).

## 3. A sparse, uniform sign

Use R159's signed operator
\[
 \mathcal L y=-a^2(s^2y'/(1+s^2))'
 +[(1+s^2)/s+ab(s^2-1)/(1+s^2)]y'+(1+bR_*)y,
 \quad R_*=\frac b{1+s^2}+\frac{2as}{(1+s^2)^2}.
\]
Its equation \(\mathcal L Y=\gamma R_*\) follows by integration by parts, including the jump at zero (R159). Write \(f=C_0 w-k(w^2-2w^3/3+w^4/6)\) and \(e=4(bZ-\gamma)/(bd)\) if \(b>0\), zero otherwise. Normalize
\[
 (f-e)/B^4=T-Uv-Jv^4,\quad
 J=k/6,\quad U=(C_0-2k/3)/B^3,\quad T=U/B+(k/6-e)/B^4.
\]
Since \((1+s^2)^2\partial_s/s=-\partial_v/v\), differentiation gives
\[
 \frac{(1+s^2)^2}{s B^4}(\mathcal L f-beR_*)'
 =-2kv^2+a^2A+b^2D+abN/\sqrt{1-v^2},
\]
\[
 \begin{aligned}
 A&=-Uv(6-35v^2+35v^4)-4Jv^4(30-104v^2+80v^4),\\
 D&=-2T+3Uv+6Jv^4,\\
 N&=2Tv(4v^2-3)-U(2-19v^2+20v^4)-Jv^3(20-94v^2+80v^4).
 \end{aligned}
\]
For an independent check, if \(g=(f-e)/B^4\), the terms before applying \(-\partial_v/v\), up to an additive constant, are \(g-vg'\), \(-v^3(1-v^2)(2-5v^2)g'-v^4(1-v^2)^2g''\), \(v^2g\), and \(\sqrt{1-v^2}[-v^2(1-2v^2)g'+2v^3g]\), respectively. In particular there is no extra factor \(v^2\) on the U term of N.

We show the derivative is strictly negative for \(s>0,\ a+b>0\). The following polytope contains all the parameters:
\[
 0\le k\le1.20,\quad
 1.414-.236k\le U\le1.415-.100k,\quad
 .707U-.073+.041k\le T\le .733U+.073+.049k.
\]
Indeed \(\sigma>.93,\ 1/B<.733,\ 1/4\le1/B^4<.292\). For the only nontrivial bound, \(ab\le k/8\) by AM–GM. With \(z=k/8\),
\[
 U\le(4-16z/3+z^2)(2-z)^{-3/2}
 \le\sqrt2-.80z
\]
by the tangent at zero, since the second derivative times \((2-z)^{7/2}\) is \(-9-z^2/4\).

Use the piecewise affine lower bound H for \(\sqrt{1-v^2}\) with successive vertices
\((0,1),(.6,.8),(.75,.66),(.8,.6),(1,0)\). On each interval use degree-nine Bernstein coefficients, denoted by brackets. For \([H]_i>0\), form
\[
 X_i=[H(6.5v^2-A)]_i/[H]_i,\quad
 W_i=[H(4.5v^2-D)]_i/[H]_i,\quad
 Y_i=[5.5Hv^2-N]_i/[H]_i .
\]
The following are strict rational lower bounds over the eight vertices obtained by taking the indicated successive k,U,T endpoints:
\[
\begin{array}{c|rrr}
 v\text{ interval}&X_i&W_i&4X_iW_i-Y_i^2\text{ if }Y_i<0\\\hline
0,.6&.462&.819&-\\
.6,.75&.260&.917&.147\\
.75,.8&.311&1.021&.306\\
.8,1&.779&1.064&2.427
\end{array}
\]
In the first row \(X_0=0\) is omitted, with \(Y_0>0\). At the last index of the last row \([H]_9=0,\ N(1)=2T-3U-6J<0\). To replicate these short signs by hand or in the companion, use
\(\sum_{d=0}^j\binom jd l^{j-d}(h-l)^d\binom id/\binom8d\)
for the degree-eight coefficient of \(v^j\) on \([l,h]\) at i. For a product with H take the mixture of indices \(i,i-1\) with weights \((9-i)H(l)/9,iH(h)/9\); for N use 1 instead of each H value.

Thus for \(0<v<1\), \(P=2kv^2-a^2A-b^2D>0\) and \(HP>abN\), first at the vertices and then by affinity of the **quadratic forms**, not of their discriminants. This suffices because \(H\le\sqrt{1-v^2}\).

To conclude, \(D_*=4(Z-Y)-df\) has a double zero at \(\sigma\) and \(\mathcal L D_*=4Z-d(\mathcal L f-beR_*)\) strictly increases to the same finite limit as \(D_*\) at infinity. R159's signed maximum argument therefore gives (236.1): for \(a>0\), if \(\mathcal L D_*(\sigma)\ge0\), the double zero makes \(D_*\) negative and initially decreasing to the right, impossible given the positive limit and the forbidden negative minimum. Thus it is negative at \(\sigma\) in the operator sense and \(D_*''(\sigma)>0\). Going left, \(D_*\) must stay positive and increase in the leftward direction since a positive maximum is forbidden. To the right the operator must eventually turn positive, or the increasing \(D_*\) contradicts its nonpositive limit; after that switch no nonpositive interior minimum is possible. At \(a=0\) the first-order integrating factor suffices, with direct equality in the unperturbed case \(a=b=0\).