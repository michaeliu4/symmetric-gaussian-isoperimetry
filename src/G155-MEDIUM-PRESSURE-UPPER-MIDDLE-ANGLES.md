# G155. Joint support, angular resolvent and the medium-pressure scalar comparison

This proves the **second** sign of (109.1) with V110 §3's amended r and .516 center, on
\[
             .38<x\le.50,\quad 0<s\le1.70,\quad .065\le b\le.10.
\]
Assume V109–110 and the cited R179/R184/R187/T145a inputs on an actual T133 maximizing pair. This is pointwise, with no global bound on x. Neither the spatial sign nor any conclusion about the full profile follows from this alone.

## 1. Joint aperture

Use \(x=\sum\alpha_i^3,\ t=\max\alpha_i,\ z=a\sum\alpha_i,\ a=1/U,\ b/2\le a\le b,\ da^2\le1.32,\ V=\sum\alpha_i^4-x^2,\ G=s^4V\). Divide x into the following intervals, open on the left and closed on the right:
\[
\begin{array}{cc|cc|c|ccc}
 l& X &z_0&z_1&t_1&\mu_1&\mu_2&\mu_3\\ \hline
 .38&.40&.83&.884&.7033&.21&.40&.49\\
 .40&.425&.81&.869&.7175&.24&.38&.46\\
 .425&.45&.81&.850&.7347&.24&.35&.43\\
 .45&.50&.79&.831&.7509&.29&.32&.39
\end{array}
\]
Then \(z<z_1\). Indeed if \(z\ge z_1\), the first V102 aperture inequality
\(z\le at+\sqrt{(da^2-a^2)(1-t^2)}\)
implies \(z_1\le.10t+\sqrt{1.31(1-t^2)}\), since \(t\ge x>.38\); solving gives \(t<t_1\). The last V102 aperture inequality now gives
\[
 x\le t_1-\frac{(t_1z_1-.10)^2}{1.32t_1-.10z_1},
\]
bounded above by .37925, .39890, .42380, .44854, respectively, a contradiction.

Use R184, writing its real-power polynomial lower bound as \(F_{184}\), so \(4(1-Y_x)\ge F_{184}\). At all s, T145a gives \(4(Y_x-Y)\ge WG\) with the **billed** W from V109. On \(z\ge z_0\) use instead R187; its lower t bounds follow from that same V102 aperture. On \(1.15\le s\le1.25,\ 1.25\le s\le1.40,\ 1.40\le s\le1.70\) respectively, we have
\[
  4(Y_x-Y)-WG\ge\frac{\mu_i V}{s}
  \ge \frac{\mu_i}{s}\frac{(xz-.10)^2-((x-l)z)^2}{1.32-z^2}.
  \tag{155.1}
\]
The first sign just subtracts \(w\exp[\theta(1-1/s^2)]\) at each upper s endpoint from the corresponding R187 entry at the lower s endpoint. The exponentials can be bounded using the degree-six Taylor sum plus twice the next term. The second sign is Cauchy with weights \(\alpha_i^2\) on \(\alpha_i-x\) and \(a/\alpha_i-z\), followed by taking an affine minorant. Denote the final RHS by E on this enhanced region and put \(E=0\) elsewhere.

## 2. Scalar minorant

Take \(Z=\max(z,.10)\), \(r=((Z-.10)/.83)^2\); h and f are exactly V109–110's blends. Write \(q=s^2,\ \delta=q-1+bsx\). The V100 formula for \(p_0=sP_0\) uses .0065 in place of .023 as in V101. Let
\[
 \begin{split}
 c&=.48889\quad(s\le1),\qquad c=.49\quad(s\ge1),\\
 d&=-.0139\quad(s\le1),\qquad d=.00012-.0917b\quad(s\ge1),\\
 C_1&=-.002156(1-s)\quad(s\le1),\qquad
 C_1=.488(.20b-.01)(f-.49)\quad(s\ge1),\\
 J_0&=.226x[.345-.36(x-.38)],\\
 C_D&=\min(q,1)[d(q-1)-.00584bsx].
 \end{split}
\]
Then the difference in the target inequality is bounded below by
\[
\begin{split}
 \mathcal P={}& F_{184}+E-\frac{h^2\delta}{1-bsx}
   -\delta[r p_0+(1-r).5289 q]-r C_D\\
 &+(q-1)(f^2-c^2)+C_1+2[f-.516(s Z+.01)]^2\\
 &-2.4s^3(.93-Z)[b(Zx-.10)+.005]-bs^3\min(s,1)J_0\\
 &-.0065(1+s)[(s-1)^2+.05(s-1)_++ .000625]-.10(x-b)^2-.02(s-1)_+^4 .
\end{split}\tag{155.2}
\]
Indeed:
* (110.1) and \(b^2\le.165b-.0065\) give \(-.0139\le D(.10)\le .00012-.0917b\le-.00584\), yielding \(C_D\). The low delay occurs at \(s=1.0015^{10}\).
* \(.48889\le f_*\le.49,\ b^2/2\le B\le.01\); \(f\ge.49+.22(s-1)\), so \(2B f_*(f-f_*)\ge C_1\) using \(b^2\ge.20b-.01\) on the right. The new squared term is valid since \(f\ge f_L>.516(.884s+.01)\), by the two linear slopes of \(f_L\).
* In the R term \((.93-z)(zx-a)\) increases up to \(z=.10\) on the low range and \(a\ge b/2\); apply the same tangent bound for \(b^2\). The hinge bound follows from \(J_F\le.226x(x^{1/3}-x)\) and \(x^{1/3}\le.725+.64(x-.38)\) by concavity.
* \(0\le 1-S\le bx/2\le.025\). Also \(b\le1/\sqrt{k-1}\) by R179 §1, since \(u+.413u^3\le u/\sqrt{1-u^2}\), \(u=1/\sqrt k\). This proves the last line, with the stated direction of the inequalities.

## 3. Polynomial signs

The minorant (155.2) is separately concave in b and x for fixed Z,s in each row. In particular \(-h^2\delta/(1-bsx)\) is separately concave by \(\delta/(1-bsx)=q-1+bxs^3/(1-bsx)\), E is affine in x, and the adverse x-quadratic coefficient from \(J_0\) is at most \(.226\cdot.36\cdot.10\cdot1.70^3<.04\), covered by .10. Use both endpoints of b and both x endpoints, taking W according to the indicated row. Only bivariate polynomial signs remain.

Below 1 multiply by \(1-bsx\) and use Bernstein degrees \((12,4)\) in \((s,Z)\). Above 1 set \(s=y^{20}\), multiply by \(y^{30}(1+s)^8(1-bsx)\), and in the three enhanced regions also multiply by \(1.32-Z^2\). Take degrees \((290,4)\) in \((y,Z)\), or \((290,6)\) for the enhanced regions. Use seven rectangles:
\[
\begin{array}{c|c|c}
 \text{radial formula}&s\text{ or }y&Z\\\hline
 \text{left}&[0,1]&[.1,z_1]\\
 \text{delay}&[1,1.00075]&[.1,z_1]\\
 \text{post-delay}&[1.00074,1.0071]&[.1,z_1]\\
 \text{post-delay}&[1.007,1.027]&[.1,z_0]\\
 \mu_1&[1.007,1.0113]&[z_0,z_1]\\
 \mu_2&[1.0112,1.017]&[z_0,z_1]\\
 \mu_3&[1.0169,1.027]&[z_0,z_1]
\end{array}
\]
Here the rectangles extend slightly past the formula transitions to enclose the exact endpoints. The first four use \(E=0\), the last three the post-delay formula and (155.1). Bernstein coefficient minima over the four choices of endpoints exceed the following bounds, by x row:
\[
\begin{array}{c|rrrrrrr}
 .38&.01509&3.531&.707&19.50&4.562&8.234&9.923\\
 .40&.02351&5.779&4.701&30.71&9.557&12.36&8.052\\
 .425&.03648&9.294&9.289&30.81&14.42&21.38&14.48\\
 .45&.05192&13.41&13.51&43.07&22.50&30.19&14.49
\end{array}
\]
For direct reproduction, the coefficient column for the monomial \(u^i\) on \([l_0,r_0]\) in degree n is the power-coefficient vector of
\((l_0+r_0X)^i(1+X)^{n-i}\) divided entrywise by \(\binom nj\); apply in both variables. This is an ordinary binomial identity; an optional exact-arithmetic replay is included. Thus the scalar sign holds with strict reserve, in this chamber only.
