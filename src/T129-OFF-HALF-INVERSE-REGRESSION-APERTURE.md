# T129. A uniform inverse normal-regression gate on the whole remaining off-half aperture

Let \(c=1/\sqrt\pi,\ D=\tau_{78}-1/2,\ p=I_\infty(1/2+D)=j_8(1/2+D)\), using the knot and attainment inputs of B048. Thus
\[
 .074293<D<.075,\qquad p>.54973,\qquad .56418<c<.56419 .
\]
Use the B053 half value \(I_\infty(1/2)=c\) only in §4. At any \(0<\delta<D\), by G029 let \(P=I_\infty(1/2+\delta)\) be realized by a smooth compact convex essential core with \(H=u-b\), in the larger-side orientation. The result for **every** such winner (not just at differentiability volumes) is
\[
 0<b<.38,\qquad b Z\prec .8 M,\qquad
 Z=EA^2=E(q\nu\nu^\top),\quad M=EA .                             \tag{129.1}
\]
All notation below follows T124–125. In particular \(q=s^2,\ s=|A|,\ X=1-Eq,\ U=Eu,\ S=E\nu\nu^\top,\ T=M+bS,\ m=Es,\ J=Es^3\). Thus T125's exact weighted inverse regression is available with its **positive spectral denominator**, without any pressure truncation or width hypothesis. It does not by itself give the missing profile equality.

### 1. Joint scalar bound, with the endpoint and pressure kept correlated

B048 ensures \(I_\infty(1/2+x)+3x^2/2\) is concave on \([0,D]\), since the rank-8 floor there exceeds 3. The first variation supplies slope \(-b\) to the original profile, so \(b\ge3\delta>0\). At the right endpoint \(D\), the left derivative of the original profile is at least \(j_8'(1/2+D)\): the profile is bounded above by the candidate with equality at this endpoint. In particular the **left** positive pressure is at most \(R-7/R<.38\), where \(F_8(R)=1/2+D\). For an elementary check the existing knot bracket \(D<.074294\) implies \(R<2.84255\) by
\[
 F_8(r)=1-e^{-r^2/2}\big(1+r^2/2+(r^2/2)^2/2+(r^2/2)^3/6\big);
\]
at 2.84255 the value is greater than .57430 (use the positive degree-24 exponential sum) and \(2.84255-7/2.84255<.38\).

Write \(y=D-\delta\). Comparing supergradients of the curved profile and evaluating the supporting line at the endpoint gives
\[
 b\le .38-3y=:\bar b,\qquad
 P\ge p+by+1.5y^2 .
\]
As in T124.4, the exact exterior volume with Jensen now gives
\[
 1.329X+E\sum_i\frac{\kappa_i^3}{1+\kappa_i}
 \ \le\ 3b+\frac3c\log\frac{(1-2\delta)c}{P}
 \ <\ .427.                                                       \tag{129.2}
\]
Indeed the volume factor is \(1/2-\delta\), replacing \(1/2\) in T124.4. Substituting the displayed lower bound on P gives an upper estimate for the middle expression which increases in b (derivative \(3-3y/[c(p+by+1.5y^2)]>0\)). At \(b=\bar b\), bound the numerator by \(c_0(.851414+2y)\), \(c_0=.56419\), and denominator from below by
\(d=.54973+.38y-1.5 y^2\).
Thus the ratio is at most \(1-z/d\), with \(z=d-c_0(.851414+2y)>0\) throughout \([0,.075]\) by its endpoint values and concavity. Use \(\log(1-z/d)\le-z/d-z^2/(2d^2)\), replacing the coefficient \(3/c\) by \(3/c_0\) since the log is negative. The needed polynomial
\[
 3(zd+z^2/2)-c_0(3\bar b-.427)d^2
\]
has degree 5 and all six Bernstein coefficients on \([0,.075]\) strictly above
\((.0000575,.000890,.001507,.001817,.001750,.001287)\), respectively, by replacing \(y^j\) at index i by \(.075^j\binom ij/\binom5j\), zero when \(j>i\). This checks the final strict sign in (129.2).

### 2. Excluding a bad direction

Suppose some unit e gives \(bv\ge.8\alpha\), where \(v=E|Ae|^2,\ \alpha=E A(e,e)\). The ordinary even-stability matrix inequality S80 as proved in T124 gives
\((2+X)T\succeq b(I+2S)\), hence
\[
 (2+X)\alpha\ge b(1-X E\nu_e^2)\ge b(1-X).
\]
Here \(X\ge b/U\ge b^2/2\) by centered stability and R27. Therefore \(v\ge v_0=.8g/(2+X)\) with \(g=1-X\), and \(M\succ0\) independently. The directional Cauchy step of T124.4, using \(bU\le2\), bounds the left side of (129.2) from below by
\[
 F(X,v,b)=1.329X+\frac{.8}{.8+b}v+\frac b{2+b}(g-v)^2 .
\]
This increases in \(v\in[0,g]\) since the linear coefficient is at least \(.8/1.18\) and the negative derivative costs at most \(.38\). With \(v=v_0\), the function increases in X since \(0<-v_0'=2.4/(2+X)^2\le.6\), so its derivative is at least \(1.329-.6-.38>0\). Also \(X<.427/1.329<.322\) by (129.2). At \(v=v_0\), F decreases in b: indeed \(v_0/g>.344\), and
\[
 2(g-v_0)^2\left(\frac{.8+b}{2+b}\right)^2
 \le 2g(1-.344)^2(1.18/2.38)^2 < .8(.344)g < .8v_0 .
\]
But \(F(.115,v_0(.115),.38)>.42812\). It follows that
\[
                         X<.115,\qquad v>.334 .                    \tag{129.3}
\]
These bounds are conditional on a bad direction and are not imposed on all chambers.

Set \(W=|Ae|^2/q\in[0,1]\), \(l=EsW\le\alpha\le v/r\), \(r=.8/.38\). Since \(s^3-s\ge-2/(3\sqrt3)=-c_1\), Cauchy gives
\[
 J-m\ge v^2/l-l-c_1(1-l^2/v)
 \ge v(r-1/r+c_1/r^2)-c_1>.1886 .
\]
Here \(Es^3W\ge v^2/l,\ EW\ge l^2/v\) and the first expression decreases in l up to \(v/r\). On the other hand T124.2 and \(J\le1/(1-b/2)\) give
\[
 J-m\le\sqrt{(X-b/U)bJ}
 \le\frac{\sqrt{b(.115-b^2/2)}}{.9}
 \le\frac{(2\cdot.115/3)^{3/4}}{.9}<.162 .
\]
This contradiction proves (129.1).

### 3. Consequence for the geometry

With \(D_0=M-bZ\succ .2M\succ0\) the T125 block inversion (which needs only S2, \(M\succ0\), and positivity of \(D_0\)) now gives, for each smooth even h,
\[
 E(1-q)h^2\le E|\nabla h|^2+
 b\operatorname{tr}(Z_hD_0^{-1}Z_h)
 \le E|\nabla h|^2+5b E[h^2\operatorname{tr}A^3+A(\nabla h,\nabla h)],
 \qquad Z_h=E qh\,\nu\nu^\top .
\]
The first, unrounded inequality is usually the useful one. No free-coordinate extension at a prescribed minimizer is being inferred.

### 4. Sharper low-pressure, all-mass comparison

For either a dimension-free or a prescribed-dimensional actual minimizer at \(1/2+\delta,\ \delta\ge0\), suppose it has an ordinarily stable smooth compact convex essential chamber, \(H=u-b,\ 0<b\le.06454\), and its slope \(-b\) is a supergradient of that profile. Its profile at half is at least c by B053, so \(P\ge c-b\delta\). Therefore
\[
 3b+\frac3c\log\frac{(1-2\delta)c}{P}
 \le 3b-3\sqrt\pi(2-\sqrt\pi b)\delta\le3b ,
\]
by differentiation of the log with the tangent lower bound. This supplies the T124.4 input with \(3b\) replacing \(3.093 b\); hence T124–126 transfer without the width input. In particular \(S\prec3T,\ Z\prec3M\). The proof of T126.3 gives
\[
 \zeta=E\operatorname{tr}A^3
 \le 7.5[b-\sqrt\pi(2-\sqrt\pi b)\delta],\qquad X<9.31b^2,\quad
 G=E(s-1)^2(s+1)<17.67 b^2 ,
\]
where for the first bound one uses the uniform bracket \(1.329 b x+(1-\sqrt{b(x+\sqrt x)})/2>.40,\ x=X/(b\zeta)\). For \(u=\sqrt x\ge .89\) this follows from \(1/2-(1+1/u)/(16\cdot1.329)>.40\) by completing the square. For \(u\in[0,.89]\) use \(f=(.2+2.658bu^2)^2-b(u^2+u)\): its derivative in b is at most \(.0632u^2+.913u^4-u\le0\), and at \(b=.06454\) its degree-four Bernstein coefficients on \([0,.6],[.6,.89]\) have minima \(>.00655,>.00239\), respectively. This proves the strict bracket.
**Internal check.** The coordinator independently derived the endpoint log bound and bad-direction inequalities, and recomputed the degree-five and two degree-four Bernstein bounds by exact rational arithmetic. The degree-five minima by index start .00005750583608 and .00089074265808; the two degree-four minima are .00655834547 and .00239078414. The degree-24 exponential lower bound yields (F_8(2.84255)>.57431397). The high-pressure part of this theorem is specifically about the remaining off-half (I_infty) aperture, not arbitrary prescribed optimizers.
