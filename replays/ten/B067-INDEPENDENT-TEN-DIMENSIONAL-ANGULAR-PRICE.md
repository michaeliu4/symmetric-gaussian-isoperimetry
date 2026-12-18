# B067. Independent support and angular price verification for the nine/ten comparison

Use the S98t hypotheses: smooth compact centrally symmetric convex core in dimension ten, ordinary even volume stability, \(H=u-b\), \(m\in[.56496671,.56496672]\), \(P/m\in[.978,.9791]\), \(b\in[.3332,.341]\). Let \(q=|A|^2,\ \zeta=.76,\ T=E x\nu^\top,\ N=E\nu\nu^\top\), and \(R\in[3.17213,3.17214]\). Then the stated support/curvature bounds of S98t hold and
\[
 \|(T-\zeta N)^\circ\|_F^2
       \le .0378\,E|x-R\nu|^2=.0378\,E[G+(u-R)^2].
\]

## The two support and mean-square curvature inputs

Independently expand S98t's short-support expectation and long-support polynomial. The short identity uses
\((sM(s))'-s(sM(s))=1\), \(D_\gamma s=-s+bz\), and weighted divergence, so neither large support nor a free line is assumed. The stated Taylor tail in \(M_+\) bounds the sum by its geometric majorant. The minimum directed discriminant coefficient is .011545142871. For the long bound the general R117/R121 hypothesis \(L_0>3\sqrt3,(n+1)/L_0^2<.08\) holds at \(L_0=19.3\); the exact translated quartic minimum is .0001218483586555. These give \(u>2.27\) and \(|x|<19.3\). 

The S98t/R123 exterior reciprocal-hazard integrals are independently enclosed by the Gaussian moment recurrence at \(r=3.1753412\), above the pressure radius at .341. Values are \(I_{10}(r)\in[.7841815423317690,.7841815423317691]\) and \(Q_{10}(r)\in[.1266033364404845,.1266033364404846]\). The ratio \(P/(1-m)>1.2701\) follows even from the lower p and m ranges of S98t. Its R123 comparison gives \(3-Eq<2.132335<2.133\). The arithmetic replay keeps interval endpoints throughout.

## An independent centered-matrix price

Set \(C=2.133\) and \(F=E xx^\top=I-N+bT\) from the radial-coordinate drift. The ordinary S80 inequality is \(CT\succeq b(I+2N)\). In particular \(T\succ0\); \(N\succ0\) because the centered convex body is compact and has interior, so its normals cannot be everywhere orthogonal to a nonzero direction. Put \(Z=T^{-1/2}NT^{-1/2}\). The covariance Schur estimate \(F\succeq T N^{-1}T\) gives \(I\succeq T^{1/2}(Z+Z^{-1}-bI)T^{1/2}\), whereas S80 gives \(bI\preceq T^{1/2}(C I-2bZ)T^{1/2}\). Thus every eigenvalue z of Z satisfies \(3z+1/z\le b+C/b<6.743\), so \(.159<z<2.09\).

Write \(D=R^2-bR+1,\ \eta=(R-\zeta)/D,\ \alpha=(1+\zeta(R-b))/D\). Then \(\alpha+\eta R=1+b\eta,\ \alpha R=\zeta+\eta\). Consequently, with \(W=x-R\nu,\ V=\alpha\nu-\eta x\),
\[
 E(WV^\top)=T-\zeta N-\eta I,\qquad
 E(VV^\top)=\eta^2 I+T^{1/2}\big[(\alpha^2-\eta^2)Z+(b\eta^2-2\alpha\eta)I\big]T^{1/2}.
\]
We claim \(\|E(VV^\top)\|_{\rm op}\le K=.0378\). Here \(K<\eta^2\), so **the lower S80 bound**, not the upper covariance Schur bound, has the needed direction. It suffices to show
\[
 b[(\alpha^2-\eta^2)z+b\eta^2-2\alpha\eta]\le
       (K-\eta^2)(C-2bz).
\]
The inequality is affine in z. At z=.159 and 2.09 substitute the formulas for \(\eta,\alpha\), multiply by \(D^2\), and check the positive difference on the radius/pressure rectangle; its Bernstein coefficient minima in degree \((4,3)\) exceed .08620 and .03248 respectively. Thus the operator inequality follows. If \(Q=E(WV^\top)\), then \(\|Q\|_F^2=E\langle W,QV\rangle\le \sqrt{E|W|^2}\sqrt{K\|Q\|_F^2}\), proving the claimed trace-free estimate. This independently checks the angular price without a delicate subtraction estimate for a Schur residual.

