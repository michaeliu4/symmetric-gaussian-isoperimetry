# V118. Normalized trace at the medium-pressure aperture

Use the V117 hypotheses \(.10\le b\le.15\), and its conclusions. Then
\[
                 \boxed{\quad\ell^2=d a^2<1.38,\qquad \ell^2\le2y.\quad}
\]
This is an integrated support cap at a T133 maximizer. In particular it is not a pointwise curvature ratio restriction.

As in V108, \(\ell^2\le2y-b^2y(2y-L)\le2y\) by S80 and \(L<.593\). We can restrict to \(y\in[.69,1]\). In V108 take the M floor \(g=.487\) times b from V117 §4. With
\[
 e=(1/g+b)/4,\qquad \epsilon=(1+by)(y/g-1)/4,\qquad
 D_0=y/g-ye-\epsilon=(1+2y/g-by^2/g)/4,
\]
the two-point minorant there, **retaining** \(\epsilon\,\operatorname{tr}M^2=\epsilon(1-X-\sum V_i)\), yields
\[
 \ell^2\le 1+e\,W(1)/b+\epsilon(1-b^2y)
       -b^2(y+y^2)+D_0\Lambda+\sum_i B_iV_i,                     \tag{118.1}
\]
\[
 B_i=D_0+\frac e b\left[\frac{(1+a)^2}{(1+m_i)^2}-1\right].
\]
Here \(V_i=E|(A-M)e_i|^2\) in an orthonormal M eigenbasis with eigenvalues \(m_i\).

Put \(D_+=.25+1.027 y-.051y^2,\ J=D_++1.102(y-g)\). Then
\[
 D_0\le D_+,\quad B_i\le J,\quad (B_i)_+ m_i^2\le 2.28 b^2 y^3 .
\]
For \(m_i\le a\) use \(2+a+m_i\le2(1+m_i)^2,\ 2e<1.102\) and, with \(r=m_i/a\le1\), \([1.36+1.102(1-r)]r^2\le1.36\), since \(D_+/y<1.36\). For \(r\ge1\),
\[
 B_i/y\le 1.36-.55(r-1)(2+.15(1+r))/(1+.15r)^2.
\]
Indeed the subtracted coefficient before bounding it is \(e(2+a(1+r))/(1+ar)^2\), decreasing in y and then decreasing in b at \(y=1\), by factoring it as \([e/(1+br)][1+(1+b)/(1+br)]\). On \([1,4]\) the quartic
\[
 (2.28-1.36r^2)(1+.15r)^2+.55r^2(r-1)(2+.15(1+r))
\]
has degree-four Bernstein coefficients \(>.0057\) cutting at \(1.5,1.8,1.9,2\). Beyond 4, \(B_i<0\) by monotonicity of its original expression in \(m_i\).

V117 gives \(\|S\|<.20/(1-.735 b)<.225\). Thus V108's normal correction after discarding \(B_i\le0\) gives
\[
 \sum_i B_iV_i\le J E|sW_0-m C_0|^2+2.945 b^2 y^3,
\]
since \(2.28/.775<2.945\). Here \(W_0,C_0\) are as in V117. The full tensor, not directional, ground estimate gives
\[
 b^{-2} E|sW_0-m C_0|^2\le3.945 k+2.76h
 \le3.945(T+.033)+2.76\cdot.033+3.245L .
\]
Indeed \(\|C_0\|_F^2\le1+Esx^2/m<1.11\) by \(\mathcal Y<2.70,\ h<1.23,\ m>.968\), using
\(Esx^2\le b^2(\mathcal Y+\sqrt{\mathcal Y h})\). Since \(W_0,C_0\) are positive semidefinite their squared distance is at most 3.11. V95's calculation therefore gives
\(E q|W_0-C_0|^2/b^2\le(3.574 k+.4665h)/1.8125\).
Twice this plus \(2\cdot1.11h\) suffices; complete the square with (117.5).

Finally \(L\le1.125T\) by (117.4), and \(T\le1.82(1-y)+.022\) by V116 and V117 §3:
\[
 T\le(1+.15/.679)(1-y)+.15[(1.59+.515)T+2.72\cdot.033+
        (1.13+1.13^2/6.36-1/.76)\,1.125T].
\]
Take \(T_+=.515\) through \(y=.729\), then \(1.82(1-y)+.022\). With \(\epsilon_+=(1+.15y)(y/g-1)/4\), (118.1) gives
\[
 \ell^2\le1+.551(1+.15/\omega)(1-y)+\epsilon_++b^2R,
\]
\[
 R=\left(D_+-\frac{.55}{.15\omega}\right)L-y-y^2-\epsilon_+y+2.945 y^3+
     J[3.945(T_++ .033)+2.76\cdot.033+3.245L],
\]
using \(e/b>.55/.15\). Test \(\omega=.679,.76\) and \(L=0,1.125T_+\) by separate affinity. On both y intervals the collected cubic Bernstein coefficients of R exceed 1.19. After taking \(b^2=.0225\), those of \( .38-.551(1+.15/\omega)(1-y)-\epsilon_+-.0225R \) exceed .00203. This proves the claim.