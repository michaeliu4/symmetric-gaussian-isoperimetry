# S-OPTION-36. Opposing angular tangents on one inward-moving boundary

**Optional substitute for S29 rows B–H and §5; same pressure strip only.** Start with S28 and S29 §§1–4 through the single initial bound A. Keep their geometric, parity and spectral inputs. On this same actual contact, \(.22\le b\le B=.25\), we obtain
\[
 D\le.445,\quad\gamma<.98,\quad\lambda<.60,\quad t<.82,\quad
 1-y>.373\gamma D,\qquad y>.67,\quad \kappa\le.960.
\]
This suffices for R271 with T268. It does **not** claim the slightly sharper .443/.954 values of S29. There is no new pressure inference.

Instead of successively improving the radial and angular boxes, let the five constraints shrink together until one is active. The price of pressure uses a single tangent to \(z\sqrt{2-2z}\), avoiding the moving maximizing root, and the size comparison uses the same translation for the top summand and for its budget. The one-parameter checks below are power expansions, not a subdivision or an iteration.

## 1. One simultaneous barrier

Use S29 notation. Thus \(D\) is the deficit, \(k=(\sigma/.40)\kappa\) with \(\sigma=.34\) for \(d\ge69\), .40 otherwise, \(z=\lambda/\gamma\), \(s_*=1.016\). In particular the four dimension-discount comparisons of S29 §1 apply whenever the proposed D ceiling is at least .31, and the lower bound on \(t/\gamma\) and upper on X are S29 §3.

Choose the **least** \(p\in[0,1]\) for which
\[
 \begin{array}{rlrl}
 D&\le d_*=.445+.255p,& k&\le K_c=.960+1.49p,\\
 \gamma&\le G=1.039+.98p,&\lambda&\le L=.635+.612p,\\
 1-y&\ge\ell\gamma D,\qquad \ell=.373-.314p+.076p^2.
 \end{array}
\]
Here L is only a ceiling for the normalized \(\lambda\), not S28's \(\Lambda/b^2\). At \(p=1\) all five conditions hold by S29 row A. We show that all are strict, so \(p=0\).

Set \(e=K_c/16,\ c_*=e d_*,\ f=1-c_*,\ g=.487-.009p,\ \gamma_-=g-(2-g)e\), and use
\[
 \begin{split}
 \omega&=.33(1-p),\qquad \rho=.614+.446p,\quad w=.672+.61p,\quad K=1.277+.842p,\\
 u&=.1415+.192p,\qquad \zeta=.067+.004p,\qquad m_0=.464-.077p,\\
 n&=g^2 f-e,\qquad v_0=Gg f,\qquad m=n/v_0 .
 \end{split}
\]
These bound respectively \(\|U\|,\|W\|,\|\Sigma^{-1}\|\) by \(\rho,w,K\), give S29's u and \(\zeta\), and \(\operatorname{Sym}(NF^{-1})\succeq m_0 bI\). Indeed apply (1) and (2) of S29 with \(D_0=d_*,G_0=G,\ell_0=\ell\); for u we take \(u\ge B(w+gB-wm)\) even where \(Bw\) is cheaper. For R255 use \(\beta=1.016/.472\): the correction \((1+r)(r-3)_+^2,\ r=\sqrt{\beta w/b}\), is convex in w by differentiation. At \(b=.22\) the relative lower bounds for \(\operatorname{Sym}(NF^{-1})/b\) at the two endpoints of p exceed \(.46456,.38718\). For \(\zeta\), the two endpoint tests in b from S29 give maxima \(<.06693,.07020\) at these endpoints of p; the intervening \(r=3\) if present costs at most .06693. Use chords.

For the scalar checks put \(J=1+\rho^2-.22\rho,\ Y=\rho-gB,\ q=B(1+\omega),\ V=\rho-q(1-\ell G d_*)\) and \(R=G-\gamma_--2(g-e)\omega-(g+\ell G)\omega^2\). The following are lower bounds by multiplication on \(0\le p\le1\):
\[
\begin{array}{rl}
1-[2+(2+Ld_*)/16]g+3g^2/16&>.00092,\\
R&>.265,\\
BJ R-2V q\ell Y fG&>.040,\\
V^2Y f-BJ[(1-g)\omega^2+R d_*]&>.00095-.01010p+.0317p^2,\\
Kf-J&>.00098,\\
x(w f+.22c_*-x)-c_*\quad(x=gB,\rho)&>.018,\ .0015\ \text{respectively},\\
(4u-w-gB)v_0+wn&>.0015 .
\end{array}
\]
The third line makes the difference in S29 (2) decreasing through its right endpoint; the next line is positive by discriminant. To reproduce, compress the negative higher powers into the linear term in the first three and last four checks. In the fourth line the first three coefficients exceed \(.000950,-.010100,.064324\); compress the negative powers of degree \(\ge4\) into the cubic to leave a cubic coefficient above \(-.032592\).

## 2. Two tangencies

For T269 we may use \(C=.201+.038p-.031p^2\). Indeed for \(p\le.23\), \(1+d_*(.38+1.71L)\le1.85951\), so S29 §4 gives \(E\sqrt q>.94\) (here q in the expectation is squared curvature, not the local scalar in §1). Beyond .23 the chosen C is at least .208. Set
\[
 H=.6638-.214p+.030p^2,\qquad A=H+.064 .
\]
Then \(H\le(1-.4C)(1-u)-.625C,\ A-H\le.625C-(1-.4C)\zeta\), by expansion. S29's Young comparison at .80 gives \(X\ge[A+(H-A)z]\gamma\); the right side before applying Young, \(t-C\sqrt{\lambda t}\), may be bounded by this same line directly. Hence
\[
 \gamma\le (2AH)^{-1},\qquad
 \sqrt\lambda\,[A+(H-A)z]\le z\sqrt{2-2z}\le .578-.05z .
\]
The latter is the tangent at \(z=.68\), where the root is .8. By the endpoint comparisons \(\sqrt L A>.578,\sqrt L H>.528\) we get \(\lambda<L\), and \(2AHG>1\) gives \(\gamma<G\). In detail, the respective differences \(LA^2-.578^2,LH^2-.528^2,2AHG-1\) are bounded below by
\[
 \begin{array}{l}
 .00227+p(.12637-.13383p+.03931p^2),\\
 .001016+p(.08925-.11951p+.03696p^2),\\
 .00391+p(.32806-.40178p+.12160p^2).
 \end{array}
\]
All parentheses decrease to positive numbers.

For the odd cost of S29 §3, take \(c_1=c_*\) (an upper bound for the actual c), \(\rho,K\) as above, and \(G,L\) for \(\gamma_+,\lambda_+\). Then
\[
 \delta\le.086+.752p,\quad m_1\ge.962-.007p,\qquad
 \Psi_-\ge.084-.138p .
\]
Use \(\sqrt{c_*}\le .164+.174p\) by squaring, then bound the products with positive coefficients by their endpoint chords. In \(\Psi_-\) use \((r+s)^2\le2.42r^2+(1+1/1.42)s^2\) with \(r^2=L/8,\ s^2=G\rho/4\), and again use the chord (endpoint lower values \(>.08490,-.05332\)). V276.3 as in S29 now gives
\[
 .4(m_1+.128)k\le .5+(1.2-2H)\gamma-.4\Psi_- .
\]
At \(k=K_c\), substituting the preceding lower bounds, the difference left minus right for \(\gamma=G\) is the concave polynomial
\(.0847364+.272108p-.361272p^2+.0588p^3\); for \(\gamma=\gamma_-\) it exceeds \(.00271+.394p\). This is impossible by affine interpolation since \(\gamma_-\le\gamma\le G\). Thus \(k<K_c\).

## 3. No remaining active face

We have \(z\ge H^2\gamma_-/2>\chi=.086-.088p+.027p^2\); the difference exceeds \(.001293-.001429p+.00222p^2\). Use S29 §4's exact damped comparison with \(s=1.106\), lower coefficient \(m_0\) in place of .41, \(m\) from §1 and \(z_0=\chi\), giving
\[
 P=1-\frac{s+B}{1+sw}\left[w+\frac{g B-wm}{1+sgB}\right]
       -\frac{B(1-\chi)}s\left[\frac{(1+sB)^2}{(1+m_0sB)^2}-1\right].
\]
Then \(P-\ell+(B/.636)(\chi-\ell)>0\): multiply by \(s v_0(1+sgB)(1+sw)(1+m_0sB)^2\) to get a polynomial bounded below by \(.01366-.00238p+.00927p^2\), compressing negative higher terms into the quadratic. Since \(\ell>\chi\), also \(P>\chi\); the exterior comparison proves \(1-y>\ell\gamma D\).

Finally (1) of S29 with \(r=\gamma-\gamma_->0\) gives
\[
 1-g>D\left[g+\ell\gamma_-+\ell r+(g-e)^2/r\right]
      \ge D\left[g+\ell\gamma_-+2(g-e)\sqrt\ell\right].
\]
To get \(D<d_*\), the polynomial
\[
 4d_*^2(g-e)^2\ell-[1-g-d_*(g+\ell\gamma_-)]^2
 >.000730+p(.022217-.039239p+.017154p^2)>0
\]
suffices, again by collecting the negative powers of degree at least four into the cubic. Thus all five conditions are strict. If p were positive, continuity would allow it to decrease. The announced barrier is reached at \(p=0\).

## 4. Final pressure from the same two lines

At \(p=0\), \( \gamma\le f(z):=2z(1-z)/(.7278-.064z)^2\). For \(z\le.40\) or \(z\ge.79\), both \(\gamma<.98,\lambda<.60\) follow by differentiation and the values \(f(.40)<.974,\ f(.79)<.724\). On \(z\in[.40,.79]\) it suffices to consider \(\gamma>.75\). Then T269 allows \(C=.187\), since \(t/\gamma\ge1-.1415-.067>.79\). In the preceding P take \(z_0=.40\), so \(P>.515\), giving \(1-y>.48\gamma D>.36D\).

Use S29 (2) now at \(\omega=.38,\ \ell_0=.48,\ \rho=.59\), keeping \(D_0=.445,\ G_0=1.039,\ g=.487,\ e=.06\); the derivative and endpoint margins of §1 exceed .00315 and .00072. As in amended S29 §5 set \(D'=D\) for \(d\le68\) and \(D'=.31\) otherwise. Then \(y<1-.36D'\), and \(y^2 c\le(1-.36D')^2 eD\) also in the discounted case (use \(y<.606\)). Use \(c_*=.06D'\) in the w and u estimates, with \(y^2e\) retained in the latter's reciprocal correction. They give
\[
 w=.59+.134D',\qquad u=.127+.011D',\qquad\zeta=.067-.045D' .
\]
For the last, R255 now gives at least \(.472b/1.016\) for the symmetric part. For w use \((w(1-.06D')+.22(.06D')-.59)(.59)-.06D'\ge0\) and the lower endpoint is cheaper. For u, multiply \(4u-w-gB+(wg/G)[1-(1-.36D')^2 e/(g^2(1-.06D'))]\) by \(1-.06D'\); the result exceeds .0028 on this interval.

Thus \(u+\zeta(1-z)\le.128+.067(1-z)\) on \([.40,.79]\). The Young comparison at .80 gives slopes \(A=(1-.4C)(1-.128-.067),\ H=(1-.4C)(1-.128)-.625C\). Now \((2AH)^{-1}<.974\) and \(\sqrt{.60}[A+(H-A)z]>.578-.05z\) by both endpoints of the shorter z interval. This proves the two remaining claims, and T269's second comparison with .182 gives \(t<.82\) as in S29. Apply T270a at \(\kappa\le(.4/.34)(.96)<1.13\), obtaining \(y>.67,\ d<(1.445-.67(.22)^2)/(.67\cdot.22)^2<66\). Thus \(\sigma=.40\) is available and \(k=\kappa\le.96\), as required.
