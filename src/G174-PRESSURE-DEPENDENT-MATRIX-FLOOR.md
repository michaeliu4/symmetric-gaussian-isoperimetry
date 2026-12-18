# G174. A pressure-dependent matrix floor, retaining mixed directions

Use the V130 contact hypotheses and bounds, \(.15\le b\le.20\), with the G171 notation and \(T<.38\). Then
\[
 \boxed{
 \begin{split}
 D/b &\succeq (.4738-.067T)I,\\
 D/b &\succeq (.4722-.0656T)I+.741(M/b-.485 I).
 \end{split}}                                                     \tag{174.1}
\]
This is a contact bound only. In particular for \(t\) normalized using the old floor \(.437 b\), every t exceeds \(1.0259\); even at \(T=.26\) the bound is \(t>1.044\). To re-use G172 at the tighter scale set
\[
 d_0=.4738-.067T,\qquad
 \theta=\operatorname{tr}(LDL^\top)/b,\quad
 \epsilon=\frac{\theta-.4722+.0656T}{.741}.
\]
Here L is any unit Hilbert–Schmidt matrix. For \(L:D=0,\ c=L:Z\),
\[
 \begin{split}
 Z_L:=\operatorname{tr}(LZL^\top)&\le.485-\theta+\epsilon,\\
 -a\operatorname{tr}L&\le -ac/.485+
 \sqrt{\frac{\epsilon}{.485}\left[\frac{y_0(1-B)}{.485}-da^2-a^2\right]},\\
 |LMZ^{1/2}|^2&\le .73\left[(.485b)^3+b\epsilon(z+.485b\sqrt z+(.485b)^2)\right],
 \end{split}                                                       \tag{174.2}
\]
where \(y_0=a/b,\ z=.238\). Indeed \(M\succeq.485 b I\) and \(\operatorname{tr}L M L^\top/b\le .485+\epsilon\). For the middle line use \(L:M=bc\) and Cauchy with \(M-.485 bI\). For the last use \(Z\preceq .73M\) and the chord for the cube on \([.485b,\sqrt z]\).

An immediate consequence for \(\theta\le1.25(.437)\): in both rows of G172 (172.1), one may replace the mixed factor \(r w\) by \(r' w'\), where \(r'=\sqrt{\theta/d_0-1}\) and \(w'\) is G172's w with \(d_0\) in place of .437. Keep **every other term**, including the quadratic in r and the left side, unchanged. This follows by redoing only the weighted trace estimate with \(D-bd_0 I\); the required comparison \(\eta w'\ge r'\) holds since \(Y\ge.807,\ d_0\le.474\) give \(w'>.50\). The middle line of (174.2) instead cancels most of the \(bc\) in the ellipse when \(y_0\) is large.

## Proof of the floor

Write \(U=M/b,\ Q=Eq,\ m=Es,\ v=\operatorname{Var}s/b^2\). From S80, \(X=1-Q\le .051,\ S=E\nu\nu^\top\preceq Z/.854\) and \(U\succeq(I-XS)/(2+X)\), so that
\[
                U\succeq .48756 I-.0292 Z .
\]
Retain the V95 directional projection (95.3) and use G173's directional constant. With \(e=\sqrt{(T-k)/T}\), or zero for \(T=0\),
\[
 \begin{split}
 Z&\preceq b^2 N I+(EsA)(QI-Z)^{-1}(EsA),\\
 N&\le n=T[2.374(1-e^2)+.20(1.174+1.106 e)]/1.75,\\
 v&\le v_*=T(.587+1.106 e+.521e^2).
 \end{split}
\]
These use V130 §1 and \(L_0\le1.174 T\). The notation \(EsA\) means \(E(sA)\).

The key is to keep the **operator** inverse for the mean term, reserving the norm bound for the covariance only. Write \(EsA=m M+B_1,\ B_1=E[(s-m)(A-M)]\), so \(B_1^2\preceq b^2v(Z-M^2)\) by Cauchy. By Young with parameter .23, the contribution of \(B_1\) is at most \(.301v(Z-M^2)\) since \((1+1/.23)b^2/(Q-z)<.301\). The mean contribution is bounded by
\[
 1.23 m^2 M(QI-Z)^{-1}M
 \preceq1.23[M^2+MZM/(Q-z)]
 \preceq1.23[M^2+.73 M^3/.711].
\]
Here \(m^2\le Q,\ Q-z\ge.711\). Thus, using \(v_*\) in the positive covariance bound and then \(b\le.20\),
\[
 Z\preceq Z_+(U)=
 \frac{.04\,[n I+(1.23-.301v_*)U^2+.253 U^3]}{1-.301v_*}.
\]
In particular for \(0\le\beta\le1\), a lower polynomial in U for D/b is
\[
             (1-\beta)U+.48756\beta I-(1+.0292\beta)Z_+(U).
\]

Verify the second line of (174.1) with \(\beta=0\), the first with \(\beta=.74\). On the spectral interval \([.485,2.44]\) only the two endpoints are needed by concavity. Above 2.44 the right side of \(Z_+\) should be **frozen** at 2.44: in the derivation its positive powers are functions of \(M\preceq \sqrt z I\prec .20\cdot2.44 I\), and \(b^2 n\le.04 n\), so the same estimate holds with the clipped polynomial. The affine term then has sufficient slope.

At each endpoint subtract the desired lower bound, multiply by \(1-.301v_*\), and check \(T=0,.38\) by concavity in T. The minima over e in \([0,1]\) are bounded below as follows:
\[
\begin{array}{cc|rr}
 \beta& U\text{ endpoint}&0&.38\\\hline
 0&.485&.0000723&.0000397\\
 0&2.44&.0792&.02271\\
 .74&.485&.0000917&.0000508\\
 .74&2.44&.0719&.01650
\end{array}
\]
These are just quadratics: for the nonconstant column, the two low-end rows use the vertex (both vertices in \((.145,.146)\)); the two high-end rows use 1. This proves (174.1).