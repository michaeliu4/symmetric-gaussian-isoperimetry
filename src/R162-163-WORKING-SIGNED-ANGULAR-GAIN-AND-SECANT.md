## R162. A diffuse angular rebate of .716 (real-rank comparison)

For a finite nonnegative list \(\alpha_i\) with \(\sum_i\alpha_i^2=1\), put
\[
 x=\sum_i\alpha_i^3,\quad V=\sum_i\alpha_i^4-x^2,\quad
 Y_\alpha=\int(C+\tfrac\gamma2\operatorname{sgn}t)e^{-bt-t^2/2}
                            \prod_i\psi(s\alpha_it)\,dt.
\]
Use R159's equal spectrum kernel \(Y_x=Y(s)\) at \(a=x\) (usually noninteger inverse square); its node is \(S>0,\ S^2+bxS=1\). Then
\[
 \boxed{\quad 4(Y_x-Y_\alpha)\ \ge\ .716 V,\quad
 x\le.1,\ S-.02\le s\le1.02,\ 0\le b\le.065,\ 0\le\gamma\le1.06 b,\ C\ge.56.\quad}     \tag{162.1}
\]
This is a local angular gain, not an integrated isoperimetric result. Passing to a discrete linear chord must still pay its interpolation error.

### 1. Pairing the two half-lines

Assume \(V>0\), the other case being equality. Under weights \(\alpha_i^2\), the mean of \(\alpha_i\) is x. Write r for its mean under the new weights \(\alpha_i^2(\alpha_i-x)^2/V\). Thus
\[
 0<r\le x^{1/3}<.465,\qquad V\le xr
\]
by Cauchy applied to \(V=\sum\alpha_i^2\alpha_i(\alpha_i-x)\).
Use \(z=s|t|\) and compare the two integrands only for \(0<z\le3.6\); elsewhere the gain has the right sign by log-Jensen. Indeed the equal kernel exceeds the product because
\(\log\psi(\pm z a)/a^2=-z^2\int_0^1 v(1\pm zav)^{-1}dv\)
on the positive domain. When the product is positive the exact difference of those logarithms is
\[
 V z^4\int_0^1\frac{v^3}{(1\pm zxv)^2}
              E_{\rm new}\frac1{1\pm z\alpha_i v}\,dv.
\]
Applying Jensen first in the new weights and then under \(4v^3dv\) (the reciprocal product is log-convex) bounds this below by \(\ell/B_\pm\), with
\[
 p=.8xz,\quad y=.8rz,\quad
 B_\pm=(1\pm p)^2(1\pm y)_+,\qquad \ell=Vz^4/4 .
\]
Use the value \(+\infty\) for \(\ell/0\). These lower estimates remain valid with infinite left side when some actual factor vanishes. Consequently the gain divided by the equal integrand is at least
\[
 \frac{\ell}{B_\pm+\omega\ell},\qquad \omega=1-.4\mathbf1_{z\le2}.
\]
For \(\omega=1\) use \(e^u\ge1+u\). Below 2, \(\ell/B_\pm\le .186/[(.84)^2(1-.8\cdot .465\cdot2)]<1.04\); use \(u/(1-e^{-u})\le1+u/2+u^2/12\), immediate from the hyperbolic series.

Set
\[
 h=\frac\gamma{2C},\quad \xi=-\tfrac12\log(1-h^2),\quad
 \eta=\operatorname{arctanh}(h)/b,\quad
 D=\frac{-\log(1-x^2z^2)-x^2z^2}{2x^2},\quad
 T=\frac{\operatorname{arctanh}(xz)-xz}{x^2}+b(\eta-z/s).
\]
Take \(\eta=0\) when \(b=0\). The two equal integrands are \(C e^{-z^2/\tau}e^{-D-\xi\pm T}\), with \(\tau=2/(1+s^{-2})\). For expectation under the probability density proportional to \(z^4 e^{-z^2/\tau}\) on the positive half-line, the result so far yields
\[
 \frac{4(Y_x-Y_\alpha)}V\ \ge\
 \frac{C\Gamma(5/2)\tau^{5/2}}s\,E[\mathbf1_{z\le3.6}\mathcal H],\qquad
 \mathcal H=\frac12\sum_\pm\frac{e^{-D-\xi\pm T}}{B_\pm+\omega\ell}.     \tag{162.2}
\]

### 2. The entropy dual

Let \(k=1.37,\ l=kxz,\ A=xz^3/6,\ v=(D+\xi)/2\). Thus \(l<1,\ 0\le A<.78\). First take the elementary square lower test
\[
 \mathcal H\ \ge\ \sum_\pm (1\mp l)e^{-v\pm T/2}
               -\tfrac12\sum_\pm(1\mp l)^2(B_\pm+\omega\ell).
\]
For the exponentials test respectively the slopes \(1\pm A\): \(e^q\ge1+(1+a)q-\phi(a)\), where \(\phi(a)=(1+a)\log(1+a)-a\). Thus their weighted sum is at least
\[
 2-2v+(A-l)T+2lAv-A^2-\tfrac14 A^4-\tfrac12 l A^3.
\]
Indeed \(\phi(A)+\phi(-A)\le A^2+A^4/4\) and \(\phi(-A)-\phi(A)\le A^3/2\); use the first two terms past the leading quadratic for the even series or the first two terms for the odd series and bound the remaining tail geometrically at .78.

We have \(\xi\le.46b^2,\ 0\le\eta\le.95\), and by series
\[
 x^2z^4/4\le D\le x^2z^4/4+.20 x^4z^6,\qquad
 .2x^3z^5\le T-2A-b(\eta-z/s)\le.23 x^3z^5.
\]
Here \(1/[6(1-.36^2)]<.20,\ 1/[5(1-.36^2)]<.23\).
To replace \((1-y)_+\) by \(1-y\) in the square cost subtract at most \(5xr(z-2.68)_+\). To see it, \((y-1)_+/(xr)\le .8(z-2.68)_+/.46^3\): for \(r\ge.46\) use \(x\ge r^3\) and \(1/(.8r)>2.68\); for \(r<.46\) use that \((.8rz-1)_+/r^4\) is increasing there. Also \((1+l)^2(1-p)^2\le1.17\) by the quadratic maximum.

Expanding the square cost and using \(\ell\le xrz^4/4\) now gives
\[
 \mathcal H\ge1-.46 b^2+xb L_1+x^2 L_2+x^4 L_4+xr Q,
\]
where
\[
\begin{split}
 L_1={}&(z^3/6-kz)(\eta-z/s),\\
 L_2={}&(3.2k-.64-k^2)z^2-(.25+k/3)z^4+z^6/36,\\
 L_4={}&-.64 k^2z^4-(.20+.23k)z^6+
 (1/30+k/24)z^8-k z^{10}/432-z^{12}/5184,\\
 Q={}&(1.6k-1.28)z^2+[(1.024 k-1.28 k^2)/100-.25]z^4
           -k^2 z^6/400+.1z^4\mathbf1_{z\le2}-5(z-2.68)_+ .
\end{split}
\]
In Q the two negative coefficients involving \(x^2\) were evaluated at \(x^2=.01\); the additional positive \(z^6\mathbf1_{z\le2}\) term was discarded.

### 3. Gaussian moments

Write \([P]=E[P\mathbf1_{z\le3.6}]\). For \(.97675\le s\le1.02,\ .976\le\tau\le1.02\), the following elementary lower bounds suffice:
\[
\begin{array}{c|rrrrr}
 & [1]&[L_1]&[L_2]&[L_4]&[Q]\\
 s\le .982&.99988&.70&-.36&-17.55&0\\
 s\ge .982&.99988&0&-.53&-19&0 .
\end{array}
\]
Here are details to reproduce the arithmetic. Full moments \(M_i=\tau^{i/2}\Gamma((5+i)/2)/\Gamma(5/2)\) suffice, subtracting tails only on positive terms. Upper tail moments at 3.6 for indices \(0,1,2,3,6,8\) are bounded by
\(.00012,.00044,.00165,.0062,.333,4.8\).
Use \(\tau=1.02\) and \(I_m(y)=\int_y^\infty w^m e^{-w^2}dw\) at \(y=3.6/\sqrt\tau\), with \(I_0\le e^{-y^2}/(2y)\), \(2I_1=e^{-y^2}\), \(2I_m=y^{m-1}e^{-y^2}+(m-1)I_{m-2}\). For L1 the averaged coefficient of \(\eta\) is negative, and that of \(1/s\) positive. Use \(\eta=.95\) and \(1/s\ge1\) or .98 respectively. The resulting full-moment bound is increasing on the indicated \(\tau\) range; the full-moment expressions for L2 and L4 are decreasing (differentiate the polynomials in \(\sqrt\tau\) or \(\tau\)). Use \(\tau\le.982\) for the first row. In Q the first three terms have full average at least \(-.238\) by the same monotone evaluation. The fourth truncated moment below 2 is \(>3.74\) by \(.976^2[8.75-2I_8(2/\sqrt{1.02})/\Gamma(5/2)]\). Finally \(E(z-2.68)_+<.0041\): the tail probability there is \(<.0152\) by the same recurrence and the log density has derivative at most \(-2\cdot 2.68/1.02+4/2.68\) thereafter. These estimates imply the table. All exponential roundings can for instance use the first 61 Taylor terms for \(e^{-r}\) for \(0\le r\le13\), with the next term as error.

The prefactor in (162.2) increases with s in this interval; take \(C=.56\). For \(s\ge.982\) it is \(>.7241\), giving \(>.717\) after the table. Otherwise \(xb\ge2(.98-s)\) since \(S\ge1-bx/2\). Thus the first-row lower multiplier is
\(.99988-.46(.065)^2-.36(.1)^2-17.55(.1)^4+1.4(.98-s)\).
Its product with the prefactor is increasing on \([.97675,.982]\) by differentiation (the logarithmic derivative of the prefactor is \((4-s^2)/(s(1+s^2))\)). At .97675 the prefactor exceeds .71812; the product exceeds .716, proving (162.1).

## R163. The discrete junction preserves .710V

In R162 assume in addition \(C\le.57\). Write \(\operatorname{lin}_x\) for interpolation in a at \(x\) between \(a=j^{-1/2},(j+1)^{-1/2}\), \(j=\lfloor x^{-2}\rfloor\) (only the one node if equal). Then
\[
 \boxed{\quad 4\left(\operatorname{lin}_x Y_a(s)-Y_\alpha\right)
                       \ge .710 V .\quad}                            \tag{163.1}
\]
In particular the noninteger isolation of R162 does not sacrifice the geometric angular rebate needed at neighboring integer knots. Neither (163.1) nor R162 bounds the separate spatial-gradient costs.

### 1. Uniform second derivative

We prove \(\partial_a^2 Y_a(s)\ge-.27\) for \(0<a\le.1\) and the parameters here. Put \(z=s|t|,\ y=ast=\pm az\). In the positive domain \(y>-1\) write
\[
 J_m(y)=\int_0^1 (v/(1+yv))^m\,dv,\qquad
 F=\log\psi(y)/a^2 .
\]
The second derivative of the product kernel \(e^F\) is
\(e^F z^4(z^2J_2^2-2J_3)\). Differentiation under the integral is legitimate locally in positive a, since cutoffs vanish to order at least 100, smooth factors have Gaussian decay, and the formula for the first two derivatives has at worst the displayed rational powers at the moving cutoff (one may enlarge the a interval slightly). For \(z\ge3\) this second derivative is nonnegative. Indeed substitute \(w=v(1+y)/(1+yv)\) to get
\[
 J_m=(1+y)^{1-m}\int_0^1\frac{w^m\,dw}{[1+y(1-w)]^2}.
\]
If \(y<0\), the bracket is between w and 1, so \(2J_3/J_2^2\le9\). If \(y\ge0\), then \(J_3\le 1/[4(1+y)^2]\) and \(J_2\ge 1/[3(1+y)^2]\) by its original definition. Hence \(2J_3/J_2^2\le4.5(1+.1z)^2\le z^2\).

For \(z\le3,\ |y|\le.3\), let \(K=1-.4y+y^2/3\). The same substitution gives
\[
 4J_3\le K/(1+y)^2,\qquad J_2\ge1/[3(1+.75y)^2].
\]
In the first bound expand \((1+u)^{-2}\le1-2u+5u^2\) for \(|u|\le.3\) and average with \(4w^3dw\); in the second apply Jensen under \(3v^2dv\). Since
\((1+y)^2/[9K(1+.75y)^4]\) is decreasing on \([-.3,.3]\) (differentiate its logarithm), its value is at least .11 on the negative half and .09 on the positive half. Therefore
\[
 [2J_3-z^2J_2^2]_+\le\frac K{(1+y)^2}(.5-c_\pm z^2)_+,\qquad
 c_+=.09,\quad c_-=.11 .
\]
The reciprocal integral for F implies \(F\le-z^2/2+yz^2/3\) by its tangent in y. On the indicated positive part for \(y\ge0\), \(e^{yz^2/3-bt}K/(1+y)^2\le1\), since its log is at most \(y(z^2/3-.3-2+y)\). For \(y<0\), \(z\le\sqrt{.5/.11}<2.14\). The log is at most
\[
 .067z+(-y)(2.4-z^2/3)+1.65y^2
 \ \le\ .307z+.0165z^2-z^3/30<.418 .
\]
Here \(-2\log(1+y)\le -2y+y^2/(1+y)\); the last cubic is maximized between 1.92 and 1.93. Thus this second multiplier is at most 1.52.

Combining with the original Gaussian weight, the negative contribution to the derivative is bounded by \(1.52 D(.11)+1.062D(.09)<.27\), where
\[
 D(c)=\frac{.57}{.976}\int_0^{\sqrt{.5/c}}
 z^4 e^{-z^2/1.02}(.5-c z^2)\,dz .
\]
Indeed \(D(.11)<.0963,\ D(.09)<.1129\) by the degree-24 upper Taylor sum for \(e^{-r}\) (term k integrates to \((-.5/(1.02c))^k(.5/c)^{5/2}/[k!(5+2k)(7+2k)]\) before the prefactor).

### 2. Chord

Rank R136 gives
\[
 (v_j-x)(x-v_{j+1})\le1.04 x^2 V,\qquad v_j=j^{-1/2}.
\]
Only \(j\ge100\) is used. For clarity, the proof there minimizes \(\sum_i\alpha_i^4\) at fixed x on its positive face. For non-nodal x the constraints are regular, so positive values solve a quadratic by multipliers. The smaller root is simple in the list by a negative tangent second variation splitting two occurrences; the list is proportional to \(1,\ldots,1,t\) with \(0<t<1\), and monotonicity of x in t gives exactly j ones. At this minimum \(V=jt^2(1-t)^2/(j+t^2)^3\). Rationalizing the two factors on the left as in Rank R136 gives a ratio to \(x^2V\) of at most
\[
 \frac{((2t+1)j+t^4+2t^3)((3-2t)j^2+3jt^2+(1-j)t^4)}
      {4j(j+t^3)^2}
 \le (2+3/j)^2/4<1.04
\]
by the arithmetic-geometric mean inequality.

By §1 the chord of \(Y_a\) at x is at least \(Y_x-.135(v_j-x)(x-v_{j+1})\). By R162 the final gain coefficient in (163.1) is at least \(.716-.54\cdot1.04\cdot.01>.710\), as asserted.

**Status.** Variations independently cold-passed R162's signed angular gain in its stated scope. The subsequent R163 interpolation and derivative controls are preserved; this is not the integrated moderate-pressure comparison.
