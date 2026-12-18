# G166. A joint angular–hinge estimate at moderate pressure

Assume the V120 paired setting with \(.10\le b\le.15\). This is a **pointwise angular comparison**; not a claim of either the remaining radial sign or of rigidity. It spends the spectral hinge in the same argument as the curvature loss. Write \(x=\sum\alpha_i^3\), \(\alpha_i\ge0,\sum\alpha_i^2=1\), \(V=\sum\alpha_i^4-x^2,\ G=s^4V\). Write \(Y_x,Y_\alpha\) as in R193. Use T150's table \(W=w{\cal B}_\theta\), and
\[
 g(t)=2.4(t-.32)_+^3+10(t-.60)_+^3,\qquad
 J=\sum_i\alpha_i(\alpha_i-x)g(\alpha_i),\qquad\nu=\min(s,.95).
\]
Only \(t\le.725\) is used, prior to any quadratic continuation at .73.

On \(.152<x\le.38,\ .88\le s\le1.70\), we have
\[
 {\mathscr A}:=4s(Y_x-Y_\alpha)-sWG-bs^4\nu J\ \ge\ c V/10^4 .
\tag{166.1}
\]
The following rows are indexed by successive upper x endpoints X, then by the ceiling P on the individual principal fractions, then the lower coefficients c on successive radial intervals cut at
\[
 .88,.95,.98,1,1.03,1.10,1.20,1.30,1.40,1.45,1.50,1.55,1.60,1.70.
\]
Use the row ending at a common angle endpoint. Either adjacent radial bound is valid at a common radial endpoint.
~~~
 X      P           c
.180   .565    342 424 445 452 593 958 1593 2305 3099 3465 3786 4099 4368
.200   .585    482 579 606 618 777 1166 1867 2632 3383 3718 4043 4357 4577
.220   .604    714 853 897 916 1054 1467 2191 2899 3607 3892 4144 4377 4549
.240   .622    1089 1299 1358 1375 1504 1890 2518 3122 3642 3858 3998 4114 4180
.270   .647    1526 1778 1853 1887 2028 2395 2951 3405 3743 3860 3952 4017 4025
.300   .670    1802 2069 2133 2158 2274 2571 2953 3230 3457 3515 3545 3545 3392
.325   .688    2138 2406 2483 2504 2613 2882 3226 3497 3701 3744 3757 3712 3488
.350   .705    2091 2256 2288 2286 2352 2532 2780 2952 3051 3032 2953 2836 2487
.365   .715    2382 2566 2604 2612 2712 2960 3290 3530 3681 3695 3636 3534 3201
.380   .725    2310 2442 2463 2462 2547 2759 3034 3217 3308 3258 3163 3026 2617
~~~
On the last three rows and last seven radial sectors, we have additionally
\[
 {\mathscr A}\ge\min\{c' V,d'\}/10^4 .
\tag{166.2}
\]
~~~
X        c'                                          d'
.350   3203 3773 4231 4416 4582 4641 4606     214 251 281 293 300 303 267
.365   3826 4448 4943 5149 5263 5325 5158     258 298 331 342 348 351 318
.380   3710 4257 4706 4837 4901 4921 4523     250 284 313 319 323 317 245
~~~

## 1. A single angular parameter

If \(V=0\) both sides vanish. Otherwise define
\[
    r=\sum_i\alpha_i^3(\alpha_i-x)^2/V .
\]
Under the probability weights \(\alpha_i^2\), the random variable \(t=\alpha_i\) has mean x and variance V. Cauchy in the t-weighted and \((P-t)\)-weighted measures gives
\[
      0\le V\le \min\{xr,(P-x)(P-r)\},\qquad P\ge X^{1/3}.
\tag{166.3}
\]
Indeed \(E[t(t-x)]=V=-E[(P-t)(t-x)]\). Set \(L(t)=g(t)/t,\ L(0)=0\). The secant \(j(t)=(L(t)-L(x))/(t-x)\) is increasing and convex: for each hinge use \(L''=2-2a^3/t^3,\ L'''=6a^3/t^4\) on \(t>a\), before its positive prefactor. Both \(j(0)\) and the divided difference \([j(P)-j(0)]/P\) increase in x, by integrating \(L'\) and \(L''\), respectively. Thus
\[
 J/V\le j_X(0)+(j_X(P)-j_X(0))r/P=:\ell(r),
\tag{166.4}
\]
by taking the chord in t under the same variance weights defining r. Keeping this r rather than just replacing it by P matters.

## 2. The perspective of the Jensen loss

Set \(u=1/s\). On either sign of the normal y-coordinate \(y=s|t_{\rm normal}|\), R187's real logarithmic comparison holds with the **actual r** on both signs: differentiate the log ratio, average the resolvent by Jensen in the variance weights, then integrate against \(4v^3dv/y^4\) of mean \(.8y\). Thus
\[
 \log(P_x(\pm y)/P_\alpha(\pm y))\ge E_0/D,
 \quad E_0=Vy^4/4,\quad D=(1\pm .8xy)^2(1\pm .8ry)_+ .
\]
A zero D means complete inward loss. Restrict \(0\le y\le4\), inward further to \(Xy\le.96\); other terms are nonnegative. With
\[
 Q(D,E)=\frac{E}{1-e^{-E/D}},\qquad
 A=\frac{\pm xy-\log(1\pm xy)}{x^2}+\frac{u^2y^2}2\pm buy-\log(1+c_\pm b),
 \qquad (c_+,c_-)=(.883,-.888),
\]
R179 gives
\[
 \frac{4s}{V}(Y_x-Y_\alpha)\ \ge\
 \pi^{-1/2}\sum_\pm \int y^4 e^{-A}/Q(D,E_0)\,dy.
\tag{166.5}
\]
Indeed \(C\ge1/\sqrt\pi,\ |\gamma/b-1|\le .001917\). Here the lower bound on C is immediate from (179.1).

The loss \(Q\) is increasing and jointly convex in D,E, with \(Q(D,0)=D,\ Q(0,E)=E\): it is the perspective of \(t+t/(e^t-1)\), convex by \(t\coth(t/2)\ge2\), and monotonicity is direct. Use for V either upper bound in (166.3), or any constant upper bound. Then \(Q\) is separately convex in y,x,r (for y note the two increasing or two decreasing nonnegative convex factors of D on the two respective signs). The logarithmic summand in A is separately convex in x,y by \(\int_0^y v/(1\pm xv)\,dv\).

## 3. Reproducing the small scalar sums

For (166.1), split r at interior tenths and \(P-x_{\rm lo}\) on each row \((x_{\rm lo},X]\). Up to this last point use V upper \(xr\); thereafter \((P-x)(P-r)\). For (166.2) use instead successive constant V ceilings \(.070,.080,.090,.105,.125,.132\) and only interior tenths for the r cuts. Here \(V\le x(P-x)\le.132\). The .070 ceiling yields c'; on the subsequent five bands multiply each coefficient by the preceding V ceiling and take the smallest to get d'.

Use successive whole intervals \([l,h]\) of length 1/15 from zero in each retained y range. In each let \(m=\int_l^h y^4dy,\ y_i=m^{-1}\int_l^h y^{4+i}dy\). In A replace the logarithmic summand by its endpoint chord evaluated at \(y_1\), the y and \(y^2\) polynomial terms by \(y_1,y_2\); replace Q by its endpoint chord at \(y_1\). Call these averaged majorants A and Q again. The function \(e^{-A}/Q\) is jointly convex; its tangent minorant at **any** \(A_0,Q_0>0\) (also \(A_0\le0\) allowed) gives a contribution at least
\[
 K[2+A_0-A-Q/Q_0],\qquad
  0\le K\le .56418958\,m e^{-A_0}/Q_0 .
\]
This is valid even after decreasing K because the original contribution is nonnegative. For efficiency choose \(A_0,Q_0\) at the arithmetic midpoints in x,r,u,b. The sum of the tangents minus \(s^5W+b s^4\nu\ell(r)\) is separately concave in x,r,b,u. For u, note \(s^5W=w(2/(1+u^2))^{5/2}\) when \(u\ge1\), convex; when \(u\le1\) it is \(w e^{\theta(1-u^2)}\) with second derivative greater than \(-1\) on \([10/17,1]\), since \(.70e^{.92(1-100/289)}\max_\theta\theta(1-200\theta/289)<.5\). In each row \(\sum K y_2/2>.5\) on the indicated rectangles. The \(\nu\) switch at .95 is a cut. Hence it suffices to evaluate at the indicated endpoints, not at any sampled spectra or surfaces.

For the table use upward rounding at \(10^{-10}\) of the individual logarithmic summands and Q before and after y interpolation, and the remaining terms of A together. For logs reduce by powers of two to \([1/2,2]\), enclosing \(\log 2\) by \((.693147180559,.693147180560)\), then use 14 odd terms at \((z-1)/(z+1)\) (tail below \(10^{-12}\)). For Q write \(E+D\,t/(e^t-1)\), \(t=E/D\), rounding t down, lower bounding \((e^t-1)/t\) by its 13-term series; at \(t\ge40\) use \(E+10^{-10}\) since \(E<9\). For the exponential in K use zero for \(A_0>22\), tangent for \(A_0<0\), otherwise the reciprocal of the upper Taylor bound through degree eight at \(A_0/256\) plus \(10^{-10}\) and eight squarings. The exponential in W uses order ten plus twice the next term. Optional exact rational companion G166-replay reproduces all the displayed bounds by this rule. This is a scalar comparison only.