# G151. Explicit full G128 window via a reserve in the paired half comparison

For all \(0<b\le .0074,\ 0\le\alpha\le1,\ s\ge0\), T127's **original** \(\Xi\) satisfies
\[
                          \Xi\ge .19 b^2.                          \tag{151.1}
\]
This yields a slope bound \(b\le53\Delta\) for the full near-half window \(0<\Delta<9\cdot10^{-6}\) of G128. Consequently G150 holds with the enlarged constants
\[
             \boxed{\Delta_0=9\cdot10^{-6},\qquad N_0=5486968450.}
\]
The argument uses the smaller pressure interval only after G128 has supplied the initial estimate, so no propagation through an unclassified jump is assumed.

## 1. Uniform reserve

Use T127's notation \(p=1+s^2,\ F=\sqrt{2/p}\) and its original splines \(h,k,P,H_*\).

* On \(s\ge1.65\), T128 already discarded the entire \(.307b^2\).
* On S98k's two chambers \(.35\le\alpha\le1,\ .8\le s\le1.65\) and \(0\le\alpha\le.35,\ 1.2\le s\le1.65\), its cleared target has lower bound .000002065. The multiplier \(w^5(w-b\alpha s w)\le(5/9)^6\), so \(\Xi\ge.000002065(9/5)^6>.19(.0074)^2\).
* On \(s\le.8\) use G126's unshifted supersolution \(Y_T\le F+\alpha^2A+b^2B\) for the original T127 density, with \(v=s^2/p\). Since \(1.1\le F\le1.416-.38s^2\) by convexity in \(s^2\), we have
\[
 A/s^4\le A_0=[1.1(-.5+.77v)+.05v^3]/p^2<0,\qquad
 B\le B_0=(1-v)(.708-.19s^2-1.5)+.10+.6v^4 .
\]
Let \(M=1.022s h^2+P,\ U=(1-s^2)H_*+4\). Then \(U>4F\) and \(16(-A_0)(-4B_0)>M^2\) by the table below. Thus \(4(-A_0)\alpha^2s^4+4(-B_0)b^2\) pays \(b\alpha s^2M\), which dominates the full T127 pressure loss. This again preserves the entire .307. Here are lower bounds on the ordinary collected-degree Bernstein coefficients in s (degree pairs \((8,20),(12,24),(12,24)\)); \(U>0\) follows by continuity from zero.
\[
\begin{array}{c|cc}
 s&pU^2-32&p^9[16(-A_0)(-4B_0)-M^2]\\\hline
 [0,.2]&.485&24.35\\
 [.2,.4]&.391&28.88\\
 [.4,.8]&.0416&17.43
\end{array}
\]
* On \(.8\le s\le1.2,\ 0\le\alpha\le.35\) use V87 §1's quartic supersolution and its exact §2 compression with the smaller \(Z=.0074\). For clarity let \(r=\alpha/b,\ t=.35/Z\),
\(e(r)=4Z^2\sum j_i r^{4-i}+4Z^4\sum m_i r^{6-i}\)
with the same V87 coefficients. Use
\[
 Q=.02458r^2-.12476r+.15888 .
\]
This majorizes the normalized error exactly as in V87: interpolate tangentially at \(r_0=2.55\) with the third condition of equality at t, and round all three coefficients upwards (before rounding they lie in \((.024576,.024577),(-.124770,-.124769),(.158872,.158873)\), respectively). On \([0,t]\) use \(e'''\ge0\); beyond t use monotonicity of \(Q/r^2\) and \(b\le Zt/r\).
Thus V87 §2 gives \(\Xi/b^2-.19\ge A r^2-B r+D_1\), where, with \(F_l,F_u,D\) from V87,
\[
\begin{split}
 A&=F_l(3s^4/p^2-10s^6/(3p^3))-.02458-Z^2(1.015/.97)s^4 h^2,\\
 B&=4s^3(1-F_l)/p^2+s^2(1.015s h^2+P)-.12476,\\
 D_1&=.307-.19-.15888+D/Z^2+(6-2F_u)/p .
\end{split}
\]
The following ordinary Bernstein coefficient lower bounds at degrees 12 and 19 give positivity by completing the square. No geometric search or arbitrary-precision integration is involved.
\[
\begin{array}{c|cc}
s&p^3 A&p^4(4AD_1-B^2)\\\hline
 [.8,1]&1.146&.469\\
 [1,1.03]&2.469&.115\\
 [1.03,1.2]&2.717&540
\end{array}
\]

## 2. Slope and endpoint

At almost every \(0<\Delta<9\cdot10^{-6}\), G128 gives the a priori \(0<b\le820\Delta<.0074\), with T127 geometry as in G128 §2. Incorporating (151.1) into that same inequality gives
\[
  .203 b^2<
  .19 b^2+\frac bU(E f)^2-.307 b^2
 \le4\left[1-\frac{c-1.5b\Delta}{P_{\rm Gauss}}\right]\le6b\Delta/c.
\]
Here \(f=.455+.35s\), \((Ef)^2/U>.640/\sqrt d\), \(b\sqrt d\le2\), as in G128 §2. Consequently \(b<53\Delta\), which extends by concavity to all supporting pressures at interior points of this interval. In particular these pressures are below .001, and G150 identifies the dimension-free profile throughout the open interval.

At the endpoint one may either use continuity for the value or note the following sharper slope justification if classification of **all** endpoint attainers is desired. G128 §1 gives an upper pressure below .064532 at the endpoint, strictly below .06454. By right continuity of the negative right slope of a concave function, the same .06454 threshold remains valid on some interval beyond it. G128 §2 uses no upper bound on \(\Delta\) except via this pressure threshold, \(P_{\rm Gauss}\le c\), the ordinary winner hypotheses near half and \(c-1.5b\Delta>0\). Thus \(b\le820\Delta\) still holds on a possibly smaller open neighborhood of the endpoint. Choosing this neighborhood to have \(820\Delta<.0074\), one obtains the improved \(53\Delta\) bound there too, hence at the endpoint for every supporting pressure.

Finally \(4/(9\Delta_0^2)=5486968449.93\ldots<N_0\); the proof of G150 §2 applies unchanged. In particular the result for arbitrary prescribed competitors still uses B038 and not an assumption that a full-dimensional minimizer is volume stable after padding.