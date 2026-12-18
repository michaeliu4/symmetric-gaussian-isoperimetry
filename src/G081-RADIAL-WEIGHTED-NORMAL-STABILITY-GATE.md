# G081. Weighted normal stability and a one-dimensional negative-index obstruction

**Scope.** Same smooth centrally symmetric compact convex stationary and ordinarily even-volume-stable Gaussian core as [G079](G079-LOEWNER-SHAPE-NORMAL-COVARIANCE-SANDWICH.md). Use \(H=u-b\), \(G=|x|^2-u^2\), \(q=|A|^2\), Gaussian boundary expectation \(E\), and \(D=D_\gamma^\Sigma\). The note gives a structural necessary condition, not a cost exclusion.

For any smooth radial weight \(f(r)\), let the odd vector \(\Psi=f(r)x\) and set
\[
 S_f=E[\Psi\nu^\top],\quad T_f=E[(1+q)\Psi\nu^\top],\quad
 \Gamma_{ij}=E[\nabla_\Sigma\Psi_i\cdot\nabla_\Sigma\Psi_j-\Psi_i\Psi_j].
\]
Here \(S_f\) is symmetric; e.g. integrate the divergence of \(f(r)x_i e_j\) across the body. For any constant \(v\), the vector \((v\cdot\Psi)\nu\) is even. The uncentered quadratic form is \(\mathbb E|\nabla(v\cdot\Psi)|^2-\mathbb E(v\cdot\Psi)^2\) since \(|\nu|=1\), \(|\nabla\nu|^2=q\), \(\nu\cdot\nabla\nu=0\). Its mean is \(S_f^\top v\); apply stability to the centered vector and sum its coordinates. This gives the full matrix inequality
\[
           0\preceq\Gamma+S_fT_f^\top+T_fS_f^\top-(1+Eq)S_fS_f^\top .
\]
The term \(T_f\) is q-free after integration: self-adjointness, \(D\nu=-q\nu\), and \(Dx=-x+b\nu\) give
\[
 T_f=2S_f-bE[f\nu\nu^\top]-E[(Df)x\nu^\top]-2E[(f'/r)X\nu^\top],
 \qquad X=x-u\nu .
\]
In particular \(f=1\) gives the same matrix stability input as the lower side of G079.

Taking the trace is simpler. The gradient calculation gives
\[
 \operatorname{tr}\Gamma=E[(n-1)f^2+2ff'G/r+(f')^2G-f^2r^2]
                         =E[(f')^2G-bu f^2]
\]
by integrating \(\operatorname{div}_\gamma(f^2 X)\). Thus
\[
 b E[u f^2]\le E[(f')^2G]+2\langle S_f,T_f\rangle_F-(1+Eq)\|S_f\|_F^2 .
\]
For the radial law of \(r\), the one-variable quadratic form \(f\mapsto E[G(f')^2-buf^2]\) is nonnegative on the kernel of \(f\mapsto S_f\). Its negative index on smooth radial test functions is therefore at most the rank of this moment map, in particular at most \(n(n+1)/2\); a larger negative-definite subspace would intersect that kernel. This observation does not use a smooth radial density or invert the Gauss map. It suggests replacing ad hoc single angular weights by a constrained one-dimensional spectral comparison, still an unfinished route.
