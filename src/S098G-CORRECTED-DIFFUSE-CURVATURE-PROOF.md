# S98g. A quantitative half-mass obstruction for diffuse principal curvature

**Normalization correction.** This version replaces the original S98g: multiplying \(W(b/\sqrt2)(-.988c)\) with \(c=b/R\) gives \(-.988b^2/R^2\), not \(-.988b^2/R\). The absorption table in §4 has been revised accordingly. The correction does not change the standalone statement of S98g, but downstream uses of the original coefficient are not justified by this note.

**Claim.** Let a smooth compact centrally symmetric convex body in rank \(n=d+1\ge3\) have Gaussian mass \(1/2\), probability Gaussian perimeter \(P\le1/\sqrt\pi\), stationary boundary \(H=u-b\) with \(0<b\le.065\), and ordinary stability against even, volume-preserving variations. Then at some boundary point
\[
                  \boxed{\ \kappa_{\max}^2>.03\,q,\qquad q=\sum_i\kappa_i^2.\ }    \tag{g.1}
\]
No free line is required. Under B048–49 this applies, in particular, to a hypothetical finite dimension-free half winner after convexification and removal of free factors. The conclusion is a necessary **concentration** condition, not an exclusion of all half winners. A high rank does not ensure that every normalized principal curvature is small. The proof uses a geometric normal-flow comparison, the Codazzi derivative penalty, and explicit scalar polynomial signs. The latter reduce to positive coefficient expansions of fixed polynomials, rather than an enumeration of shapes.

Assume henceforth that \(\kappa_{\max}^2\le.03 q\) everywhere. Use probability-normalized Gaussian surface expectation E. Set \(s=\sqrt q>0\) (as in S98d, convexity and \(\mathscr D H=H-uq\le H\) give \(H>0\)), \(a_i=\kappa_i/s,\ \sum a_i^2=1,\ \chi=\sum a_i^3\), and
\[
 x=s^{1/4},\quad y=E x,\quad R=\sqrt{1+x^8},\quad
 W(x)=\sqrt2/R,\quad K(y)=\frac1{y^2(1+y^8+\sqrt{2(1+y^8)})}.
\]
In the proof a capital \(A\) denotes the second fundamental form, while \(A_0,B_0,D_0\) below are scalar functions of x. We use \(0<y\le1\) since the centered dilation \(Q(u-U)\ge0\), \(U=Eu\), gives \(E q\le1-b/U-2\operatorname{Var}(u)/U^2\).

## 1. A pressure-sensitive gradient penalty

For \(T=\nabla A\), the Codazzi symmetry and Cauchy give
\[
 |\nabla s|^2\le (1+2\max_i a_i^2)|T|^2/3.
\]
Indeed \(\partial_k s=\sum_i a_i T_{iik}\), where the term \(i\ne k\) occurs three times in the full tensor norm, \(i=k\) once, with the groups for distinct k disjoint. Thus with \(p=1/4,\ \Gamma=3/1.06\), the intrinsic tensor drift
\(\mathscr D A=(1-q)A-b A^2\)
gives
\[
 \begin{split}
 E x^2(q-1+bs\chi)
 &=E s^{2p-2}\big[|\nabla A|^2+(2p-2)|\nabla s|^2\big]\\
 &\ge g E(1+q)(x-y)^2,\qquad
 g=(\Gamma+2p-2)/p^2>21.28.                                   \tag{g.2}
 \end{split}
\]
The equality integrates \(\mathscr D(s^{2p})\); the inequality uses ordinary stability of \(x-y\). The power \(1/4\) gives an inexpensive scalar tangent throughout \(0<s<\infty\).

## 2. The signed normal kernel

Take \(\lambda=\sqrt\pi b/2\). On the exterior the nearest-foot formula is exact and on the interior it bounds the mass above by discarding the cut constraint and using positive parts at the first focal zeros. Both masses are half; weight the outward and inward integrals by \(1+\lambda\) and \(1-\lambda\) respectively. Weighted arithmetic-geometric means at each signed distance then imply
\[
 1\le\frac{1}{\sqrt\pi P}
 \le E\sum_{a_i>0}a_i^2\,\Phi(s,a_i,b),\qquad
 \Phi=\frac1{\sqrt\pi}\int_{\mathbb R}
 (1+\lambda\operatorname{sgn}t)e^{-bt-t^2/2}
 [(1+ast)_+ e^{-ast}]^{1/a^2}\,dt.                              \tag{g.3}
\]
Indeed the original product is over the principal factors with \(as=\kappa_i\), and the weights \(a_i^2\) sum to one.

We will show, uniformly for \(0<a\le\sqrt{.03}\),
\[
 \Phi\le W(x)+A_0 b^2+B_0 ab+D_0 a^2,                            \tag{g.4}
\]
where
\[
 A_0=.503\sqrt2/R^3-.988/R^2,\quad
 B_0=\frac{x^{12}}{R^4}\left(.669-\frac{.988\sqrt2}{R}\right),\quad
 D_0=\frac{\sqrt2\,x^{16}}{R^5}\left(.084-\frac{.565}{R^2}\right).
\]
The finite sharpness of (g.4) matters, especially for the sign of \(D_0\).

Change to \(w=Rt\), \(h=s^2/R^2,\ z=a\sqrt h,\ c=b/R\). With integration measure \(dw/\sqrt{2\pi}\), write
\[
 N=e^{-w^2/2},\qquad G_z=\exp[(\log(1+zw)-zw)/z^2]\ \ (w>-1/z)
\]
and zero otherwise. The normalized kernel \(\Phi/W(x)\) is the integral of \(N^{1-h}G_z^h\) with weight \(e^{-cw}(1+\lambda\operatorname{sgn}w)\).

**Endpoint masses.** Write \(J_z(c)=\int G_z e^{-cw}\) and \(S_z(c)=\int(\operatorname{sgn}w)G_z e^{-cw}\), with \(z=0\) denoting N. By the gamma integral and the standard one-sided Stirling bounds \(1\le\Gamma(1+t)/(\sqrt{2\pi t}(t/e)^t)\le e^{1/(12t)}\) for real \(t>0\),
\[
 1\le J_z(0)\le e^{z^2/12},\qquad
 J_z(c)=J_z(0)e^{c/z}(1+cz)^{-1-1/z^2}
 \le 1+.503c^2+.084 z^2-.988 c z.
\]
For the last step, use \(\log(1+cz)\ge cz-(cz)^2/2\); \(e^{z^2/12+c^2/2}\le1+.084z^2+.503 c^2\) by the secant up to .0047, and \(e^{-v+v^2/2}\le1-v+v^2\) for \(v=cz\le.0113\) (differentiate, or use the quadratic upper bound on \(e^{-w}, w\ge0\)). The same upper bound at \(z=0\) holds for N.

**A sign estimate at the gamma mode.** Put \(r_0=\sqrt{2/\pi}\). One has
\[
 S_z(0)\le (2/3) r_0 z.
\]
Use the two solutions \(p>0,-q'\in(-1,0)\) of \(v-\log(1+v)=L>0\). Then \(p\ge q'/(1-2q'/3)\), since the derivative of the left-hand potential at this trial value with respect to \(q'\) is
\(q'/[(1-2q'/3)^2(1+q'/3)]\le q'/(1-q')\).
It follows that \(d(p-q')/dL=2+1/p-1/q'\le4/3\). Integrating \(e^{-L/z^2}\) against this difference of derivatives and dividing by \(z\sqrt{2\pi}\) proves the bound.
Integration by parts on both sides of zero now gives
\[
 (1+cz)S_z'(c)=(c-z)S_z(c)-r_0,\qquad
 (1+cz)J_z'(c)=(c-z)J_z(c).
\]
For \(0\le t\le c\), \(J_z(c)/J_z(t)\ge1-z(c-t)\), while \(J_z(c)/J_z(0)\le e^{c^2/2}\). Integrating the quotient yields
\(S_z(c)\le r_0(.669z-.988c)\), using \(cz\le.0113\); it also holds at \(z=0\).

**Price of the geometric interpolation.** For any \(A,B\ge0\) and \(0<h<1\),
\[
 (1-h)A+h B-A^{1-h}B^h
  \ge\frac{h(1-h)}2\,\frac{(B-A)^2}{(1-\theta)A+\theta B},
 \qquad \theta=(2-h)/3 .
\]
For example at \(A=1,B=v>0\), divide the gap by \((v-1)^2\). The fractional-power beta integral gives \((\sin\pi h/\pi)\int_0^\infty t^h/[(1+t)^2(v+t)]\,dt\). Write the integrand as \(t^h/(1+t)^3\) times \(1/[1+(v-1)/(1+t)]\); the first factor including the prefactor has mass \(h(1-h)/2\) and mean of \(1/(1+t)\) equal to \(\theta\). Jensen proves the claim; use continuity at the endpoints.

Use \(A=N,B=G_z\) and bound the weight on the gap below by \((1-\lambda)e^{-cw}\). By Cauchy with \(w^3\), the integral of the rational quotient against \(e^{-cw}\) is at least
\[
 \frac{\left(\int w^3(G_z-N)e^{-cw}\right)^2}
 {\int w^6((1-\theta)N+\theta G_z)e^{-cw}}
 \ \ge\ \frac{(4.85z)^2}{18.98}.
\]
Here are explicit moment checks. The difference \(G_z-N\) has the sign of w on the entire line including the zero extension. At zero tilt the normalized third, fourth and sixth gamma moments (divide by \(J_z(0)\)) are
\[
 5z+6z^3,\quad 3+26z^2+24z^4,\quad
 15+340z^2+1044z^4+720z^6
\]
by integrating \((1+zw)G_z'=-wG_z\). Thus the fourth and sixth **unnormalized differences** from N are at most \(27.1z^2,375 z^2\), using \(J_z(0)\le1+.084 z^2\). Using \(e^{-cw}\ge1-cw\) gives numerator before squaring at least \(z(5+6z^2-27.1cz)>4.85z\). The sixth-moment difference only decreases with c. The Gaussian sixth moment at c is \(e^{c^2/2}(15+45c^2+15c^4+c^6)<15.23\); and \(375\theta z^2\le 375\cdot .03/3=3.75\). This proves the quotient estimate.

Consequently the interpolation saves at least
\(.565 h(1-h)z^2\), since \((1-\lambda)4.85^2/(2\cdot18.98)>.565\). Combining the endpoint estimates and this saving gives
\[
 \Phi/W(x)\le 1+.503 c^2+.084 h z^2-.988 h c z
            + (b/\sqrt2)(.669 h z-.988 c)-.565 h(1-h)z^2,
\]
as required for (g.4).


## 3. The scalar tangent

Continue S98g with the same symbols as in the kernel proof. Define
\[
 f_y(x)=W(x)-1+K(y)x^2(x^8-1).
\]
Thus \(f_y(y)=0\). The following tangent inequalities are the radial reason for the power \(p=1/4\):
\[
 f_y(x)-f'_y(y)(x-y)
   \le g_0 K(y)(1+x^8)(x-y)^2,\quad x\ge0,\quad
 g_0=
 \begin{cases}
 15,&0<y\le.90,\\
 20.2,&.90<y\le1.
 \end{cases}                                                    \tag{g.5}
\]
Here is a fixed positive-coefficient verification with no interval gridding. Set \(t=x/y,\ z=y^8/(1+y^8),\ X=1+z(t^8-1),\ A=2(1-z)+\sqrt{2(1-z)}\). On dividing by \(K(y)y^2(1+y^8)\), (g.5) is exactly \(A/\sqrt X\le P\) with
\[
 P=A(1-4z(t-1))+(g_0 X+1-z)(t-1)^2-z(t^{10}-10t+9).
\]
It suffices to take \(A=2\) and \(A=7/2-3z\) by linearity, using \(0\le z\le1/2\) and the tangent majorant of the square root at 1. Write \(F(t,z)=(X P^2-A^2)/(t-1)^2\), a polynomial of bidegree at most (26,5). For \((c,g_0)=(.302,15),(1/2,20.2)\), both
\[
 (1+w)^5 F(1+h,c/(1+w)),\qquad
 (1+w)^5(1+h)^{26} F(1/(1+h),c/(1+w))
\]
have nonnegative coefficients in \(h,w\). This proves \(XP^2\ge A^2\) throughout \(0\le z\le c,\ t\ge0\), by limits at the ends. Since \(P(1,z)=A>0\), no extraneous negative root is admitted. The cap .302 works at \(y=.90\). To reproduce the finite multiplication directly, if \(D_{ij}\) are the coefficients of \(XP^2-A^2\), put \(F_{ij}=\sum_{\ell=0}^i(i+1-\ell)D_{\ell j}\). The two arrays asserted nonnegative are precisely
\[
 \sum_{i=0}^{26}\sum_{j=0}^5 F_{ij} c^j
       \binom{i_*}{k}\binom{5-j}{m},\quad i_*=i,\ 26-i
 \quad(0\le k\le26,\ 0\le m\le5).
\]
The accompanying short rational replay performs these polynomial multiplications. This is fixed scalar algebra, but the arithmetic check is part of the proof.

## 4. Absorption of the pressure terms

By (g.4) and (g.5),
\[
 \Phi-1+K(y)x^2(q-1+bsa)
 \le f'_y(y)(x-y)+g_0 K(y)R^2(x-y)^2 + \mathcal P,
\quad \mathcal P=A_0 b^2+(B_0+K(y)x^6)ab+D_0 a^2.
\]
We show, averaging against \(a_i^2\) and E as in (g.3), that
\[
 E\sum a_i^2\mathcal P
 < (g-g_0) K(y) E R^2(x-y)^2 .                                    \tag{g.6}
\]
In all cases \(A_0<0,\ B_0\le .218,\ D_0\le .0341\); the last two bounds follow by maximizing \(.669 v^{3/2}/(1+v)^2\) and \(.084\sqrt2\,v^2/(1+v)^{5/2}\) at \(v=3,4\). Also \(ab<.0113\), \(a^2\le.03\).

**Case \(y\le.90\).** There is a definite variance. The exact exterior volume and \((1+z)e^{-z}\ge e^{-z^2/2}\) for \(z\ge0\) give
\[
 \tfrac1{2P}\ge E\left[\sqrt{\pi/2}/R-b/R^2\right]
       \ge(\sqrt{\pi/2}-.065)E[1/R].
\]
We used \(e^{-bt}\ge1-bt\). The elementary signed-distance estimate from B048 and the zero-pressure width give \(P\ge p_n e^{-b^2/2}\ge e^{-b^2/2}/\sqrt\pi\), as the modal densities decrease to \(1/\sqrt\pi\). Hence \(E[1/R]<.748\). The function \(x\mapsto1/R\) is \(1.5\)-Lipschitz (the maximum absolute derivative occurs at \(x^8=7/5\)), and exceeds .836 at .90. It follows that \(E(x-y)^2>(.088/1.5)^2\). Since \(K(y)\ge K(.90)>.395,\ E x^6\le1\), the left side of (g.6) divided by K is at most
\[
 .0113+\frac{.0113\cdot .218+.03\cdot .0341}{.395}
 <.0202< 6.28(.088/1.5)^2,
\]
proving (g.6).

**Case \(y\ge.90\)** (use the weaker \(g_0=20.2\) here). We prove the pointwise strict upper bound
\[
       \mathcal P<1.06 K(y) R^2(x-y)^2.
\]
For \(x\le .84\), both \(B_0,D_0\le0\), and \(x^6/R^2<.29\); use \(.0113\cdot.29<1.06\cdot.06^2\). For \(1.08\le x\le1.16\), these signs still hold and \(x^6/R^2\le3^{3/4}/4<.57\), so \(.0113\cdot.57<1.06\cdot.08^2\). For \(x\ge1.16\), use \(K(y)\ge1/4,\ R^2\ge4\); then
\[
 \mathcal P/(K(y)R^2)\le .0113\cdot.57+.0113\cdot.218+.03\cdot.0341<.16^2.
\]

For the middle range the following elementary bounds suffice; \(B_*(x)=B_0+K(x)x^6\).
\[
 \begin{array}{c|rrr}
 x&-A_0>&-D_0>& B_*<\\\hline
 [.84,.86]&.2800&.0184&.1358\\
 [.86,.90]&.2748&.0230&.1426\\
 [.90,.96]&.2588&.0332&.1562\\
 [.96,1.02]&.2325&.0462&.1795\\
 [1.02,1.03]&.2273&.0484&.1843\\
 [1.03,1.04]&.2218&.0474&.1894\\
 [1.04,1.05]&.2162&.0460&.1946\\
 [1.05,1.06]&.2105&.0443&.1999\\
 [1.06,1.08]&.1986&.0403&.2108
 \end{array}
\]
For the first two columns the minima occur at an endpoint: in \(v=R^2\) the derivative signs are those of \(3\cdot.503\sqrt2-2\cdot.988\sqrt v\) and \(.084v^2-(5\cdot.084+3\cdot.565)v+7\cdot.565\) respectively, each changing at most from positive to negative here. For the last column, replace .988 in \(B_0\) by 1 with upward error at most \(.012\sqrt2(3/2)^{3/2}/(5/2)^{5/2}<.00316\). The resulting function is increasing: in \(z=\sqrt2/R\in[.83,1.27]\) it is
\[
 \frac{z\sqrt{1-z^2/2}}{\sqrt2}
    \left[\frac1{1+z}+(1-z^2/2)(.669-z)\right].
\]
Its derivative in z has sign opposite to that of
\(2500z^7+3662z^6-7176z^5-11993z^4+4690z^3+12007z^2+1324z-3338\);
the latter is positive by substituting \(z=(.83+1.27h)/(1+h)\) and clearing the denominator, giving positive coefficients. Evaluation at the nine right endpoints and addition of the error gives the stated bounds.

On \([.90,1.08]\), \(-K'(x)<1.66\). Indeed with \(z=\sqrt2/R,\ J=x^8/(1+x^8)\),
\(p_*=-xK'/K=2+4J(1+1/(1+z))\), so \(xp_*'\le8(p_*-2)+4J^2\). Here \(J<.66\), hence \(x^2 K''/K=p_*^2+p_*-xp_*'>0\); use the derivative at .90. K is decreasing throughout.

Write \(\alpha,\delta,\beta\) for the three decimal entries in a row \([l,r]\), and \(v=|x-y|\). For the first two rows \(K(y)\le K(x)\) and \(\beta<2\sqrt{\alpha\delta}\), so \(\mathcal P<0\). On each remaining row,
\[
 \frac{\mathcal P-1.06K(y)R^2(x-y)^2}{ab}
 <\beta-2\sqrt{\alpha\delta}+L v-Tv^2,\qquad
 L=1.66 r^6,\quad T=.265(1+l^8)/.0113 .
\]
Here \(a,b>0\) on the terms actually averaged; use AM–GM on the square terms, the derivative bound on K, and \(K(y)\ge1/4\). Since \(v\ge l-1\), the maximum of this quadratic on the half-line occurs at \(v_*=\max(l-1,L/(2T))\). Substitution gives
\(2\sqrt{\alpha\delta}-(\beta+Lv_*-Tv_*^2)>.00049\)
in each remaining row (put the two sides over a common denominator and square, or use the companion rational replay). This proves the pointwise bound and (g.6).

## 5. Conclusion and scope

Take the convex combination of the inequalities for \(\Phi\) in §4 with weights \(a_i^2\), then surface expectation. The linear tangent vanishes, and \(\sum_i a_i^2 a_i=\chi\). By (g.6) and (g.2),
\[
 E\sum a_i^2(\Phi(s,a_i,b)-1)
 <K(y)\{g E R^2(x-y)^2-E x^2(q-1+bs\chi)\}\le0 ,
\]
contrary to (g.3). This proves (g.1) under exactly the stated hypotheses. In fact, only the integrated Codazzi/stability lower bound (g.2) uses the derivative restriction; only the gamma estimate and its explicit scalar absorption use the cap on a in the kernel. Thus **one cannot infer a contradiction simply from the rank tending to infinity**: an effective proof still needs to handle undiffuse curvature or the resulting exceptional tails. No primary-source small-pressure classification is assumed.