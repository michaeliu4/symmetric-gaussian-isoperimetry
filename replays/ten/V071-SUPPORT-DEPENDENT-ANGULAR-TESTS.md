# V071. Let support itself enter the angular witness

A geometric extension of R101a/V70; smooth centrally symmetric strictly star-shaped convex core, $H=u-b$ as in V70, in any ambient rank $n=d+1\ge3$. No stability needed for this paragraph. For $G=t-u^2>0$, use
\[
 K=A(X,X)/(H G),\qquad j=|A X|^2/G,\qquad
 0\le K\le1,\quad K^2H^2\le j\le K H^2.
\]
Undefined values on $G=0$ drop out. If $H=0$, put $K=j=0$. Convexity gives the last bound by $A^2\preceq H A$.

For any differentiable function $F=F(r,u)$ define
\[
 \mathcal G(p,q)=tG\left[(p+rKH q)^2+u^2H^2 K(1-K)q^2\right].
\]
Then
\[
 u^2|\nabla_0 F|^2\le\mathcal G(F_r,F_u),\qquad
 u^2|u\psi\nabla_0 r-\nabla_0 F|^2\le\mathcal G(F_r-u\psi,F_u).
\]
Indeed the inverse transpose radial differential sends a surface gradient g to $r[g-(g\cdot X/u)\nu]$ in angular coordinates. Apply this to $g=pX/r+qAX$ and obtain equality with $H^2K(1-K)$ replaced by $j-H^2K^2$. Also $\nabla_0 r\cdot\nabla_0 u=r KH|\nabla_0r|^2$. By the chain rule and R101a,
\[
 \operatorname{div}_0(u\psi\nabla_0r)
 =r\psi(du-tH)+(G/u)(2r\psi+t\psi_r+r^3KH\psi_u).
\]
These formulas hide neither third derivatives nor derivatives of curvature.

Take any $\phi,\Psi,\psi$ depending on **both** r and u. With f, Z and the spectral price from V70 (or any analogous angular comparison), the scalar
\[
 \mathcal D=u[\phi-\alpha f+2n\Psi+r\psi(du-tH)]
              +G(2r\psi+t\psi_r+r^3KH\psi_u)
\]
satisfies
\[
 \|\Pi_2 Z\|_2^2\le E_0\left[u^{-2}\left(
 \frac{\mathcal D^2}{1-\mu}+\frac{2n}{\mu}\mathcal G(\Psi_r-u\psi,\Psi_u)\right)\right].
\]
This follows by testing a unit angular degree-two harmonic Y against Z, adding the zero pairing of $2n\Psi+\operatorname{div}_0(u\psi\nabla_0r)$ with Y and $u\psi\nabla_0r-\nabla_0\Psi$ with $\nabla_0Y$, and applying weighted Cauchy. In the V70 test replace $u\mathcal R$ by the parenthesized term and $t u J_3\phi'^2$ by $\mathcal G(\phi_r,\phi_u)$, multiplying the entire Q by u for pointwise testing only (divide back for integration). Subtracting these positive costs still gives a concave comparison separately in K and b: the coefficient of $K^2$ in $\mathcal G$ is $tG^2H^2 q^2\ge0$, and its b-curvature is likewise nonnegative. Thus the same finite polygon of curvature tangents and endpoint-pressure chord remain sufficient. Here f may depend affinely on b and $\Psi$ may absorb any b-dependent additive constant affine in b; the remaining fields are b-independent.

A useful first trial is
\[
 \phi=\phi_0+(r-u)\phi_1,\quad \Psi=\Psi_0+(r-u)\Psi_1,\quad
 \psi=\psi_0+(r-u)\psi_1 .
\]
On $u=r$ these produce the unaltered V70 witness; in particular its knot double zero is unchanged. Away from the spherical locus this allows adjusting the gradient cost according to the radial normal tilt r−u. For this affine trial all displayed costs are polynomials of degree at most six in u whenever $uf$ is affine in u. Indeed $\mathcal D$ has degree at most three: the terms $u\psi(du-tH)$ and $G\psi_r$ have degree at most three and the same holds for $GH\psi_u$. The vector square inside $\mathcal G$ uses $p$ of degree at most two, q of degree zero, $H$ affine and $G$ quadratic, for total degree at most six. This is an algebraic reduction, not itself a contact exclusion.
**Internal check.** The coordinator independently derived the radial differential, checked the curvature inequality, integration by parts and both separate concavity statements. This gives another geometric search device for the [rank-six aperture](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md), not a verified rank-seven exclusion.

