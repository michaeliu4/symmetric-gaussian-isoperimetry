# B159. A pressure-dependent matrix floor for the quarter-pressure contacts

For actual positive T133 maximizing contacts on \(.22\le b\le.25\), use the exact ties \(b<P=.246\), S98zzl, and the checked R247a/B157. Write \(U=M/b,\ D=M-bZ,\ T\) as in G174. Then
\[
 \boxed{\quad U\succ.4815 I,\qquad D/b\succ\rho I,\qquad
 D/b\succ d_T I+.674(U-.4815 I),\quad
 \rho=.4628-.110 T,\quad d_T=.4616-.107T.\quad}
\]
This is a matrix input to the integrated payment, not a payment or exclusion.

## Proof

B157 gives \(L<\min(.332676,1.432(X_{\rm ref}-y))\) and R180 gives \(X_{\rm ref}<1-.217b^2<.99\). Hence
\[
 y+L < .99+(1-1/1.432)(.332676)<1.091,\quad
 X=1-Q=b^2(y+L)<.066023,\quad Q>.9339 .
\]
Use G174's S80 identity \(U\succeq (I-XS)/(2+X)\) and \(Z\succeq S-bSF^{-1}S\succeq(1-.744P)S\) from S98zzl. The elementary coefficients then give \(U\succeq.484 I-.0392 Z\). This combines a trace bound with a directional estimate, not a simultaneous diagonalization of \(M,Z\).

Apply G174's directional projection from V95 and the \(N\) estimate of S98zzl, keeping the actual \(k\) and support fluctuation. For \(r=\sqrt{(T-k)/T}\), put
\[
 n=T[2.374(1-r^2)+P(.9241+.993r)]/1.6925,\qquad
 v=T(.46205+.993r+.533r^2).
\]
They bound the normalized angular cost and radial variance: \(L<.9241T\), \(H_*/T\le .9241+.993r\), and \(\mathrm{Var}(s)/b^2\le(\sqrt L+\sqrt{(T-k)/(1-B)})^2/2\). For \(T=0\) use \(r=0\). In the projected mean term use G174's Young parameter .23. Since \(Q-\|Z\|>.6339\) and \(Z\preceq.744M\), the covariance and cubic coefficient bounds are respectively
\[
 (1+1/.23) P^2/.6339<.512,\qquad 1.23(.744)P/.6339<.356 .
\]
Thus exactly the G174 operator calculation gives \(Z\preceq Z_+(U)\), with
\[
 Z_+(u)=P^2\frac{n+(1.23-.512v)\tilde u^2+.356\tilde u^3}{1-.512v},
 \quad \tilde u=\min(u,1.832).
\]
The spectral cap is justified by \(M/P\preceq I/[2.22P]\prec1.832I\), not by capping \(U\) on the left. The denominator is positive, since \(T<.360,r\le1\). For fixed \(r,u\) the bound \(Z_+(u)\) increases in \(T\). It also increases in \(u\) below the clipping endpoint. Every eigenvalue \(u\) of \(U\) satisfies \(u+.0392Z_+(u)\ge.484\); the quadratic minimum check at \(u=.4815\) and \(T=.360\) rules out smaller u.

For the first \(D\) bound use the lower polynomial \(.34 U+.66(.484)I-(1+.66(.0392))Z_+(U)\), obtained by blending the S80 inequality into \(D/b=U-Z\). For the second use \(U-Z_+(U)\) directly and subtract the proposed affine lower form. In each case the residual is concave in u until \(1.832\) because the quadratic and cubic coefficients of \(Z_+\) are positive, and increasing above it (respective slopes .34 and .326). It suffices to use the two spectral endpoints. After multiplication by \(1-.512v\), the residual is a concave quadratic in T at fixed r (the positive T slope of the claimed floor subtracted from the residual gives a nonpositive quadratic term after multiplication). Test \(T=0,.360\). For each of these ten checks (including the spectral check), the residual is a single quadratic in r, minimized at an endpoint or its interior vertex. Exact BigInt minima exceed .0001933 for the spectral check, .0001792 for the constant floor, and .0002379 for the affine floor.

## Directional interface

If \(\ell=L/T\ge.375\), take G182's normalized maximizing direction \(L_{\rm mat}\) with \(|L_{\rm mat}|=1,\ L_{\rm mat}:D=0,\ t=\mathrm{tr}(L_{\rm mat}DL_{\rm mat}^\top)/(b\rho)\), and \(Z_L=\mathrm{tr}(L_{\rm mat} Z L_{\rm mat}^\top)\). G182/V143's weighted Cauchy bound with \(h=a\), and B157's metric direction gain \(>1.1424\), give
\[
 1+Z_L/(\rho t)\ge 1.303\,\ell,\qquad
 1+Z_L/(\rho t)\le(1-.1831)^{-1}<1.225 .
\]
The first uses \(1.1424^2/(1+P^4(.332676)/.9375^2)>1.303\). The second follows directly from \(Z\preceq.744M\): \(M/D\) in Loewner order is at most \(1/(1-.1831)\). Apply the new affine floor to \(L_{\rm mat}\):
\[
 1/t\le \frac{\rho(1-.674(1.303)\ell)}{d_T-.674(.4815)}.
\]
The denominator stays positive. This transfers the two matrix floors to the G182/T170 selector structure using the actual normalized direction; the scalar/T170 payment itself is not asserted.
