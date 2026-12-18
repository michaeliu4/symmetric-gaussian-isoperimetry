# G137. All radial norms under a cubic aperture: paying the angular pressure

Retain (135.1), ordinary even volume stability, and G136 notation, but assume only \(x=\sum a_i^3\le.1\). This allows \(p\le x^{1/3}<.465\). Put
\[
 \Phi=\tfrac14\operatorname{tr}(A/s)^4,\qquad
 w(s)=5s^{-7/8}+1.22s^2,\qquad
 J_5=\operatorname{tr}(A/s)^5-x\operatorname{tr}(A/s)^4 .
\]

**Transfer.** If the gradient part of the integrated test obeys
\[
 E\,[\delta sP-|\nabla f|^2]\ge .014 E(K/s)-bE[sw(s)J_5],         \tag{137.1}
\]
then \(EY\le1\), strictly for any connected nonround chamber. This is the transfer matching the proposed angular correction of Reflections; (137.1), not its scalar transfer, is the separate issue. See G136 for the exact P and f. For clarity about signs, write
\[
 (\mathscr D+2\nabla\log s\cdot\nabla)(A/s)=bs(x A/s-(A/s)^2)-K(A/s)/s^2 .
\]
The drift contribution \(-2\nabla\log s\cdot\nabla\Phi\) must be retained. With that contribution, the additional gradient expression is
\[
 \boxed{\ w(s)\left(\sum_k\langle\nabla_k(A/s),\nabla_k[(A/s)^3]\rangle
 -4\Phi K/s^2\right)+(w'-2w/s)\nabla s\cdot\nabla\Phi\ },
\]
whose expectation equals \(bE[sw(s)J_5]\) by the displayed drift. It is this boxed quantity that is added to the gradient bracket.

Indeed (136.4) remains true. The only use of Codazzi there is \(K\ge|\nabla s|^2\) when integrating the drift of \(\log s\), which holds since \(p^2\le.1^{2/3}<1/4\). All nodal bounds in G136 use only \(x\le.1\). Furthermore,
\[
 0\le J_5=\sum_i a_i^2(a_i-x)^2(a_i+x)\le.565V,\qquad
 V\le x^{4/3}-x^2\le.0365.
\]
Thus it remains to prove
\[
 4(1-Y)-\delta sP+(.98+q)f^2
 \ \ge\ .03673 (5s^{1/8}+1.22s^3)V .                              \tag{137.2}
\]

In (136.6) we may increase .01 to **.03**. With exactly the same two quintics F (replace .01 by .03), for both \(A=.99,1.01\), the coefficient lower bounds after the indicated shifts are
\[
\begin{array}{c|rrrrrr}
 F(1+y)&3.9&-12&209&326&168&35\\
 (1+y)^5F(1/(1+y))&3.9&7&214&332&182&30.
\end{array}
\]
The first three entries form a strictly positive quadratic. This proves the stronger radial reserve for every s.

For \(s\le.55\), at every eligible node \(t=s/\sigma\le .552\), so the reserve is at least \(.03(1+.552)(1-.552)^2>.0093\), whereas the right side of (137.2) is at most .0066. For \(s\ge1.6\), the reserve is at least \(.03(1+s)(s-1)^2>.0068s^3\), by monotonicity after division by \(s^3\); the right side is \(<.0034s^3\) by the same division at 1.6. In both ranges the slack pays the interpolation errors \(<.012(1+s^3)(.0005)^2/4\) in G136 §4; use the primal chord alone.

In between use V97 §§1,3 (the scaled discrete angular gain also in R166) to retain \(4({\rm lin}_x Y_z(s)-Y)\ge .720\,\mathcal B(s)s^4 V\). On \([.55,1]\) the coefficient is \(.720s^4[2/(1+s^2)]^{5/2}\), at least .192 at .55, with logarithmic derivative in s times s at least 1.5, while the required coefficient starts below .178 and has that derivative at most .70. On \([1,1.6]\) the coefficient is at least \(.720/s\ge.45\), versus the required coefficient below .379. These margins pay the interpolation errors as \(\theta\le1.04 x^2V\). This proves (137.2). Combining it with (136.4) and (137.1) proves the transfer; strictness follows as in G136 from the radial and angular remainders.
**Internal check.** Reflections and the coordinator independently verified the scalar transfer and coefficient bounds. See B065 for its combined scope after R167.
