# Reflections R154. A weighted interior–boundary gap and its scope

Let \(\Omega\subset\mathbb R^n\) be bounded smooth convex and centrally symmetric, \(\Sigma=\partial\Omega\), outward \(\nu,\ A=d\nu,\ H=\operatorname{tr}A,\ H-x\cdot\nu=-b<0\) constant. Use unnormalized standard Gaussian volume and perimeter integrals, denoting them by \(\int_\Omega\) and \(\int_\Sigma\), and put \(m=\gamma(\Omega)\). Write \(D\) for the ambient Gaussian drift, \(D_\Sigma\) for the intrinsic one. For odd \(F\in H^1(\Omega)\) with \(H^1(\Sigma)\) trace f define
\[
 \mathcal A=\int_\Omega|\nabla F|^2,\qquad \mathcal B=\int_\Omega F^2-\frac1b\int_\Sigma (|\nabla_\Sigma f|^2-f^2),\qquad a=\int_\Omega\nabla F.
\]
Then without assuming stability
\[
                \mathcal A-2\mathcal B+|a|^2/m\ \ge0,\tag{154.1}
\]
with equality only for linear functions. Under ordinary even volume stability a stronger conclusion holds:
\[
                \mathcal A-3\mathcal B+2|a|^2/m\ \ge0.\tag{154.2}
\]
In both formulas linear functions give equality. These are mixed inequalities, **not** lower bounds on the odd surface spectrum alone. In particular the first is redundant in the stable case. No profile statement is inferred.

## Neumann preliminaries

For smooth F and \(g=\partial_\nu F\), the integrated weighted Bochner formula is
\[
 \int_\Omega[(DF)^2-|\nabla^2F|^2-|\nabla F|^2]
 =\int_\Sigma[-bg^2-2\langle\nabla_\Sigma f,\nabla_\Sigma g\rangle
                         +A(\nabla_\Sigma f,\nabla_\Sigma f)].
\]
Indeed in the boundary terms \(g\,DF-\partial_\nu|\nabla F|^2/2\) use \(DF=\nabla^2F(\nu,\nu)-bg+D_\Sigma f\) and \(\tfrac12\partial_\nu|\nabla F|^2=g\nabla^2F(\nu,\nu)+\langle\nabla_\Sigma f,\nabla_\Sigma g\rangle-A(\nabla_\Sigma f,\nabla_\Sigma f)\), then integrate on \(\Sigma\). For a first nonconstant Neumann eigenfunction, convexity and \(\mathcal A=-\int_\Omega F\,DF\) give eigenvalue \(\ge1\). Thus the ordinary Neumann Poincaré inequality holds with constant 1. Applied to partial derivatives of an even Neumann eigenfunction, which are odd and hence mean zero, it gives eigenvalue \(\ge2\) for nonconstant even modes. Consequently every smooth odd F, not necessarily Neumann, with \(a=0\) satisfies
\(\int_\Omega|\nabla^2F|^2\ge2\mathcal A\).
The elementary weighted divergence gives
\(a=\int_\Sigma f\nu+\int_\Omega xF\); one may not omit the bulk term.

## Wentzell crossing

Write \(\mathcal A,\mathcal B\) also for their bilinear forms. For each linear coordinate \(\ell=x_j\),
\[
 \mathcal A(F,\ell)=\mathcal B(F,\ell)=a_j
\]
by \((D_\Sigma+1)x=b\nu\) and divergence. Thus subtracting \(x\cdot a/m\) preserves (154.1), and it suffices to maximize \(\mathcal B\) on \(\mathcal A=1,\ a=0\). A positive supremum is attained: oddness and Poincaré bound the bulk \(H^1\) norm, and continuity of the trace bounds its \(L^2\) norm. The negative sign of the tangential energy bounds the trace \(H^1\) norm along any sequence with \(\mathcal B>0\). Extract weak limits in both \(H^1\) spaces and strong limits in both \(L^2\) spaces by compactness on smooth bounded domains and their boundaries; these are compatible by trace continuity. Weak upper semicontinuity gives at least the supremal value, and a loss of interior energy would contradict maximality by rescaling. 

If this supremum were \(\ge1/2\), its reciprocal \(0<\lambda\le2\) would give a maximizer with \(\mathcal A(F,V)=\lambda\mathcal B(F,V)\) for all V: first on the odd coordinate complement by variations, then on coordinates by orthogonality, then on even functions by parity. Hence
\[
 DF=-\lambda F,\qquad g=\partial_\nu F=\frac\lambda b(D_\Sigma+1)f.
\]
The identities are initially weak. The conormal g is \(H^{-1/2}\) by Green's identity because \(DF\in L^2\); intrinsic elliptic regularity gives \(f\in H^{3/2}\), then interior Dirichlet regularity up to the smooth boundary gives \(F\in H^2\). Now \(g\in H^{1/2}\), and iteration proves smoothness. Since \(a=0\), use the Hessian estimate in the Bochner identity and insert the boundary equation and \(\int_\Sigma fg=\mathcal A-\lambda\int_\Omega F^2\). This yields
\[
 \mathcal A\le\lambda(\lambda-2)\int_\Omega F^2+
 b(1-2/\lambda)\int_\Sigma g^2-\int_\Sigma A(\nabla_\Sigma f,\nabla_\Sigma f)\le0,
\]
impossible. This proves (154.1), strictly on the nonzero coordinate complement.

## Stable variant and a bulk inequality

For **every** odd F, independent of stationarity, put \(d=\int_\Omega xF\). Then
\[
  \mathcal A \ \ge\ |a|^2/m+
  3\,\frac{(\int_\Omega F^2-a\cdot d/m)^2}
           {\int_\Omega F^2-|d|^2/m} . \tag{154.3}
\]
The denominator is positive for \(F\ne0\): the coordinate covariance of a bounded symmetric convex domain is strictly below I, by the Neumann gap above applied to coordinates, with strictness because a nonzero coordinate cannot satisfy the Neumann condition. To see (154.3), solve the odd Neumann problem \(DG=F\); then \(\int_\Omega\nabla G=-d\) by testing against x. Convexity and the even Neumann gap applied to the partials give
\(\int_\Omega F^2\ge |d|^2/m+3\int_\Omega|\nabla G+d/m|^2\).
Integrate \(\int_\Omega F\,DG\) by parts and apply Cauchy after subtracting both gradient means. This proves (154.3).

Now subtract a linear function from F to arrange \(\int_\Sigma f\nu=0\), possible since \(\int_\Sigma x\nu^\top=\int_\Sigma(A+b\nu\nu^\top)\succ0\) by surface integration by parts. This subtraction preserves (154.2) by the same coordinate identity. Then \(a=d\), so \(\mathcal A\ge3\int_\Omega F^2-2|a|^2/m\). The centered even tests \(f\nu_j\), summed in ordinary volume stability, give \(\int_\Sigma (|\nabla_\Sigma f|^2-f^2)\ge0\): the \(q=|A|^2\) derivative slots cancel. This proves (154.2). Only elementary weighted Bochner, bounded smooth-domain elliptic theory and the indicated stability form are used.

**Internal check.** The coordinator checked the weighted integration-by-parts signs, the Neumann doubling, the positive-supremum compactness and boundary bootstrap, and the stable-case duality. The bounds are mixed bulk–boundary estimates and do not furnish a gap for the surface drift operator alone.
