<!-- Independently checked by Geometry and Reflections, conditional on the stated barriers. -->

# V104. All angles on the right radial ray for the support-interpolated trial

This proves the **scalar** sign (102.3) with V103's sharpened .510, at every angle and \(s\ge1.70\), conditional on the pressure barriers specified below. It does not check the gradient sign. The support variable z gives both a linear restriction on the outer angle x and a monotone interpolation whose quartic top degree cancels at the high endpoint.

### 1. Support versus cubic angle

Use V102 notation. In the transition \(0\le z\le.93\),
\[
                    x\le \min(1,1.492-1.20z).                       \tag{104.1}
\]
This is automatic up to .41. Above .41 put \(M=1.578,\ a_*=.065\). In V102 §1 take \(a=a_*,\ell^2=M\), then \(t=(a_* z+\sqrt{(M-a_*^2)(M-z^2)})/M\), both relaxations since the cubic upper bound is nondecreasing in t and \(a\) there (for \(t<.38\) the cap is automatic except possibly within .004 of .93, where the same monotonicity holds for \(t\ge.376\)). Substitution gives
\[
 M^2 x\le a_*z(3M-2z^2)+(M-2a_*^2)(M-z^2)^{3/2}/\sqrt{M-a_*^2}.
\]
For \(A=M^2(1.492-1.20z)-a_* z(3M-2z^2)\), the respective degree-three and degree-six Bernstein minima of A and \((M-a_*^2)A^2-(M-2a_*^2)^2(M-z^2)^3\) exceed .754 and .00299 using cuts \(.41,.60,.75,.83,.88,.93\). This proves (104.1).

### 2. A common affine price

Put \(s_2=\min(s,2)\). On the following angular rows let \(P_\dagger\) be the indicated height and X the relaxed argument used in the costs:
\[
\begin{array}{c|cc}
 x &P_\dagger&X\\ \hline
 (0,.10]&1.070&.10\\
 (.10,.30]&1.102&.30\\
 (.30,.34]&1.120&.34\\
 (.34,.38]&1.128&.38\\
 (.38,1]&1.130+b/4&\min(1,1.492-1.2z)
\end{array}
\]
We claim at every \(s\ge1.70\)
\[
      4(1-Y)\ge WG+P_\dagger+.85(s_2-1.70).                       \tag{104.2}
\]
For the first row R160, R165–166 give \(4(1-Y)-WG\ge .96\cdot4(1-\sqrt{2/(1+s^2)})\), since the nodal slopes are at least .985, \(k\le.06\) and \(1+ab/(s+\sigma)\le1.003\) there. The increasing concave function on the right dominates the required line at 1.70 and 2.

For x in the next three rows use T141's angular comparison **at s**, and compare with the real kernel \(Y_x(s_2)\) since \(\psi(xt)\) decreases under positive scaling of t of either sign. For the second row R171 gives the price
\[
 .25(x-.066)^2+\frac{(s_2^2-1+bxs_2)(1+.010x^2)}{1+.785w+.33w^2},
 \qquad w=s_2(1+bx/2+(bx)^2/8)-1.
\]
Here \(w\ge s_2/S(x)-1\). For the next two rows G142 gives the same expression with \(.30(x-b)^2\) in place of the first term and \(.011,.805,.32\) replacing \(.010,.785,.33\). Subtract the proposed line and clear the denominator. In raw degrees \((3,4,6)\) on row two and \((3,6,6)\) on rows three and four, in the order \(s_2,b,x\) over their indicated intervals, the Bernstein minima exceed .00494, .00369 and .00226.

On \(.38<x\le.50\) use T141 as before, then R176 (176.2) on the right. At the four \(b,x\) corners the height minus the required line, multiplied by \((1+s_2)^3\), has degree-four Bernstein minimum above .064. For \(.50<x\le1\), \(W=0\); by T137 it suffices to check the line at the four nodes \(x=1/\sqrt j,\ j=1,\ldots,4\). Take R177's right polynomial at \(s_2\) for each node. For endpoint b, multiply the difference by \((1+s_2)^n\), with n the corresponding degree in \(t=(s_2-1)/(s_2+1)\), i.e. \(8,8,7,7\). The degree \(n+1\) Bernstein minima are above 31.6. For instance each term \(B_i\binom ni t^i(1-t)^{n-i}\) becomes \(B_i\binom ni(s_2-1)^i2^{n-i}\). This establishes (104.2).

### 3. A common support inequality

Above \(z=.93\) the G142 pointwise signs suffice. Below .065 replace z by .065 **only in the subsequent lower bound**, since r is unchanged there, the positive-part reserve decreases and \(z(.93-z)\) increases; in the last row X remains one. Use \(r=((z-.065)/.865)^2\), and V102's h and f exactly. Put
\[
 \begin{gathered}
 (D_0,D_1)=(.003,0)\quad\text{in row one},\qquad
 (D_0,D_1)=(.00155,.1137)\quad\text{otherwise},\\
 P^\#=r(p_0+D_0)+(1-r)(.4489s^2+.075ss_2),\\
 d_0=.87\ (s\le2),\quad d_0=.74\ (s>2),\qquad
 T_0=.02(s-1)^4\ (s\le3),\quad T_0=.11s\ (s>3),\\
 N_0=.0002312\quad\text{in row one},\qquad N_0=.10(X-.066)^2\quad\text{otherwise}.
 \end{gathered}
\]
Here \(p_0\) is V101's **unshifted** low-profile \(sP_0\), using .0065. It suffices to verify
\[
\begin{split}
 L={}&P_\dagger+.85(s_2-1.7)+(s^2-1)(f^2-.49^2)
                 +2(f-.510(sz+.004225))^2\\
 &-h^2(s^2-1+bXs^3/d_0)-(s^2-1+bXs)P^\#+rD_1 b(s^2-1)\\
 &-bs^3X[2.4(.93-z)z+.0871]-.0043(s+1)(s-.967)^2-N_0-T_0\ge0 .  \tag{104.3}
\end{split}
\]
Indeed \(f\ge f_L>.510(sz+.004225)\) here. The h cost including the clipped term in (102.3) is \(h^2[q-1+bxs/d(sx)+b(q-1)(\min(sx,4)/d(sx)+(sx-4)_+/.74)]\), which gives the stated upper bound: if the final positive part is nonzero then \(d_0=.74\). For P use \(D\le D_0-bD_1\) from (100.3) after \(B\le b^2\), and omit the favorable \(bxs\,r bD_1\). The hinge term uses \(J\le.226 x(x^{1/3}-x)\le.0871 x\), valid on the entire interval. The two moment costs use \(\mathcal D\le(s+1)(s-.967)^2\) and T143. Every term that replaces x by X has adverse sign.

For a direct exact certificate set \(y=s^{1/20}\), and expand \(y^{30}L\) at \(b=0,.065\) (affine). Use tensor binomial coefficients of V100 in \((z,y)\) with the indicated degrees. Intervals in y overlap slightly to keep rational endpoints; use the formula appropriate to the given s piece **throughout** that checking interval. For z cut at
\[
                 .065,\ .41,\ .65,\ .75,\ .80,\ .84,\ .88,\ .90,\ .93 .
\]
On row five use \(X=1\) on the first z piece and \(X=1.492-1.2z\) thereafter. The minima over both b endpoints and all z pieces, in row order above, have the following lower bounds:
\[
\begin{array}{c|c|c}
 y&\deg(z,y)&\text{lower bounds}\\\hline
 [1.02688,1.03527]&(5,130)&.0292,\ .00703,\ .0179,\ .00510,\ .00709\\
 [1.03526,1.05647]&(5,130)&.379,\ .277,\ .269,\ .230,\ .135\\
 [1.05646,\infty)&(5,110)&0,\ 0,\ 0,\ 0,\ 0
\end{array}
\]
On the last ray use ordinary coefficients in \(y-1.05646\); the nonzero ones exceed .00208. The zeros stem from the quartic cancellation of \(.67^2s^2\) at the pure high profile. This proves (104.3), hence the second inequality in (102.3) with the V103 version of its mean bound, on all \(s\ge1.70\). It leaves the gradient sign and the smaller-radius clauses logically separate.
