## R59 (Rank). Cost-free centering against ambient translations

Use the outward stationary setting: a smooth compact centrally symmetric convex core, \(H=u-\mu,\ \mu>0\), and ordinary even volume-stability. Write \(E\) for normalized Gaussian boundary average, \(A=d\nu\), \(q=|A|^2\), \(u=x\cdot\nu,\ X=x-u\nu,\ G=|X|^2,\ t=|x|^2,\ U=Eu,\ V=\operatorname{Var}(u)\), \(D=\Delta-X\cdot\nabla,\ L=D+1+q\). For any even vector field \(W\) with \(EW=0\), componentwise stability says \(Q(W):=-E W\cdot LW\ge0\). The notation
\[
 T=E x\otimes\nu=E A+\mu M,\qquad M=E\nu\otimes\nu
\]
gives a symmetric positive definite \(T\) by integration by parts, since a bounded smooth core has normals spanning the ambient space.

**Coupled odd tests.** For any smooth odd scalars \(h,g\) define
\(C=E hX,\ B=E h A X,\ D_g=E g\nu\), vectors in the ambient space. For a vector \(z\) write \(|z|_{T^{-1}}^2=z\cdot T^{-1}z\). Then
\[
\begin{aligned}
0\le {}&E\{G(|\nabla h|^2-qh^2)+2h^2|A X|^2
          +|\nabla g|^2-g^2-4h\nabla g\cdot A X\}\\
 &+\mu\,|D_g+2B/\mu|_{T^{-1}}^2
  -\mu\,|C-2B/\mu|_{T^{-1}}^2 .\tag{59.1}
\end{aligned}
\]
In particular, taking \(g=2(u-c)h\) for an arbitrary constant \(c\),
\[
\begin{aligned}
E[(G+4(u-c)^2)|\nabla h|^2]
\ge {}& E[(qG+2|A X|^2-4A(X,X)/\mu)h^2]\\
&+\mu\,|E h(X-2A X/\mu)|_{T^{-1}}^2 .\tag{59.2}
\end{aligned}
\]
All tests here live on the original surface; no extra free direction or unrestricted-volume stability is assumed.

Indeed \(D x=-x+\mu\nu,\ D\nu=-q\nu,\ D u=(1-q)u-\mu,\ \nabla u=A X\), and therefore
\[
 D X=-X-2(Du)\nu-2A^2 X,\qquad
 L(x_e\nu)=2A e+\mu\nu_e\nu
\]
for constant \(e\). It follows that \(Q(hX)=E[G(|\nabla h|^2-qh^2)+2h^2|A X|^2]\), \(Q(g\nu)=E[|\nabla g|^2-g^2]\), and the cross term is
\[
 Q(hX,g\nu)=2E hg\,D u+2E g\nabla h\cdot\nabla u=-2E h\nabla g\cdot\nabla u,
\]
using \(\nu\cdot\nabla_i X=-\nabla_i u\). To center \(hX+g\nu\), subtract \(x_e\nu\) with \(e=T^{-1}(C+D_g)\). The net change in \(Q\) is \(2e\cdot(2B+\mu D_g)-\mu e\cdot Te\), exactly the difference of squares in (59.1). Finally
\[
 \mu|D_g+2B/\mu|_{T^{-1}}^2\le E[g^2+(4/\mu)h^2 A(X,X)]
\]
by Cauchy against arbitrary constant vectors and \(T=E A+\mu M\). Completing the differential square \( |\nabla g-2h\nabla u|^2\) proves (59.2).

**Two consequences.** Sum (59.2) over \(h=X_i\). The identity \(D G=2(|\nabla X|^2-G-2|A X|^2)\) and \(\nabla G=2(X-uA X)\) give
\[
\begin{split}
 2E|X-uA X|^2+\mu\|E[X\otimes(X-2A X/\mu)]T^{-1/2}\|_F^2
 \le E[(1-q)G^2+4G A(X,X)/\mu+4(u-c)^2|\nabla X|^2].
 \tag{59.3}
\end{split}
\]
Here \(\nabla X\) is the derivative of an ambient-valued function. Alternatively take \(h=\nu_i,\ g=2(u-c)\nu_i\) in (59.1) and sum. The exact identity \(2E \nu\otimes A X=\mu E X\otimes\nu\) follows from self-adjointness pairing \(D X\) with \(x\) and integration by parts on the \(D u\) term. Thus
\[
  2 E|A X|^2+4 E(1-q)(u-c)^2
 \le \mu\|(T+E[(u-2c)\nu\otimes\nu])T^{-1/2}\|_F^2 .\tag{59.4}
\]
Equations (59.3)–(59.4) couple support fluctuations and anisotropy but are not a roundness theorem.

**If a convex pressure contact also satisfies \(Q_a(f)=Q(f)+a(E f)^2\ge0\) for all even \(f\):** put \(C_t=\operatorname{Cov}(u,t)=\mu V+E A(X,X)\) using \(D t=2(d-t+\mu u)\) in boundary dimension \(d\). Then
\[
 4 C_t^2 \le [(a-2)U^2+\mu U-2V]
 \,[E(1-q)(t-Et)^2-2\mu C_t] .\tag{59.5}
\]
This is Cauchy for \(u,\ t-Et\), since \(Lu=2u-\mu\) and \(\operatorname{Var}(t)=2EG+\mu C_t\). There is no such pressure-contact assumption in (59.1)–(59.4).


Independent audit re-derived the centered difference of two squares, both gradient eliminations, the tangential moment consequences, and the separate covariance contact. The (Q_a) assumption is needed only for (59.5); neither ordinary identity excludes moderate pressure by itself.
