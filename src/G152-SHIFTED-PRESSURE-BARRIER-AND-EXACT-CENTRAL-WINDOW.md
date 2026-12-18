# G152. Shifted two-stage pressure barrier and improved explicit aperture

Retain B049, T120, G128 and G150–151 notation. With no finite-rank or paired-knot assumption, the dimension-free right pressure satisfies
\[
                 b(x)<53x\qquad (0<x\le .00005).
\]
Consequently G150 holds with
\[
               \boxed{\Delta_0=1/53000,\qquad N_0=1248444445.}
\]
The larger pressure interval itself does **not** assert equality on all of \([0,.00005]\) without expanding G147–149's pressure range.

## 1. Move both ends of the pressure barrier

Take \(x_0=.00005,\ B=.064539\). Keep G128's \(p_0,D_0,D_1,c_-,c_+\); the anchor is still the known dimension-free crossing of ranks seven and eight. Suppose \(b(x_0)\ge B\) and put \(t=x-x_0,\ X=D_0-x_0\). For a previously proved slope floor \(b(x)\ge B+r t\) on \([x_0,D)\), use
\[
 L=p_0+B(X-t)+r(X^2-t^2)/2\le P(x)\le
 M=c_+-Bt-rt^2/2 .
\]
This follows by integration to either endpoint using \(D\ge D_0\) and \(P(x_0)\le c_+\). Initially take \(r=3\) by T120. For a trial \(g(t)=B+ut+vt^2+wt^3\) define
\[
 \begin{split}
 y=1.9999-g'M,\quad z=(c_+-L)/L,\quad
 \mathcal L=-\frac3{c_+}\sum_{k=1}^6\frac{(2x)^k}k
                   +\frac3{c_-}(z-z^2/2+z^3/3),\\
 W=(g+y)L^3(.329y-3g-\mathcal L)+(1+g)y L^3.
 \end{split}
\]
The following are lower bounds for the minima of the ordinary Bernstein coefficients on \([0,D_1-x_0]\), using actual degrees:
\[
\begin{array}{c|ccc|rrrrrrr}
 r&u&v&w&L&c_+-L&g&g'&y&g-y&W\\\hline
 3&3.49&0&0&.54973&.001396&.064539&3.49&.03087&.03366&.0006348\\
 3.49&3.5195&-.44&3.4&.54973&.0000457&.064539&3.4868&.01423&.05030&.0000460
\end{array}
\]
The last-column degrees are 14 and 16. In particular the B049 argument gives \(a=1/U<y/g\) wherever \(b\le g\) and the regular differentiability assumptions hold: use (120.1), the logarithmic majorant at the **unshifted x**, and positivity of W. Hence \(b'>g'\) a.e. on \(b\le g\). As in T120 the nonnegative singular derivative and right continuity give \(b\ge g\) throughout. The first application therefore licenses the second slope floor; the second yields
\[
             p_0+\int_0^Xg(t)\,dt+1.5x_0^2-c_+>.000001395,
\]
contradicting \(P(x_0)\le c-1.5x_0^2\). Thus \(b(x_0)<.064539\). Right continuity of \(-P'_+\) gives \(b<.06454\) on a slightly larger interval, enough to handle any jump exactly at \(x_0\).

## 2. Two G151 reserves

The two replacements for (151.1) are
\[
 \Xi\ge .037 b^2\quad (b\le.042),\qquad
 \Xi\ge .19 b^2\quad (b\le.011).
\]
Use G151 unchanged in the high sector and S98k strip: the latter gives
\(.000002065(9/5)^6>.00007023\), exceeding both charges. In its low sector replace \(M\) by \(1.055s h^2+P\) since \(1.015/(1-.8\cdot.042)<1.055\). The second polynomial column of G151's first table now has lower bounds \(24.35,28.87,6.82\). In the central sector keep V87's compression at \(r_0=2.55\) and use the following rounded-up quadratic coefficients, with \(Z\) the indicated pressure cap and \(\varepsilon\) the target reserve:
\[
\begin{array}{cc|rrr|rr|rr|rr}
 Z&\varepsilon&Q_2&Q_1&Q_0&
 A_1&J_1&A_2&J_2&A_3&J_3\\\hline
 .042&.037&.05008&-.23451&.29039&1.029&2.563&2.244&1.758&2.469&10.796\\
 .011&.19&.026391&-.133323&.169522&1.138&.443&2.454&.0908&2.701&238
\end{array}
\]
The last six entries bound the minima in the second table of G151 (alternating columns for \(p^3A,\ p^4(4AD_1-B^2)\) in the three successive intervals), using \(Q_2,Q_1,Q_0,\varepsilon\) instead of .02458, \(-.12476\), .15888, .19. These are rational arithmetic checks; interpolation and the coefficient signs are reproduced in **geometry-G152-replay** with **geometry-G152-output**.

## 3. Assembly

G128 §2 on a slightly larger interval first gives \(b\le820x<.042\). With the first reserve, G151 §2 gives \(b\le6x/[c(.013+.037)]<213x\), hence \(b<.011\). With the second it gives \(b\le6x/[c(.013+.19)]<53x\). Here the surrounding open neighborhood is chosen small enough to preserve both strict caps. As in G151, these initially a.e. estimates extend to every supporting pressure by monotonicity and the right limits. In particular \(b\le.001\) on \(0<x\le1/53000\); G150 applies since \(4\cdot53000^2/9<1248444445\). No assumption on continuity of the optimizing core as the pressure changes is involved.