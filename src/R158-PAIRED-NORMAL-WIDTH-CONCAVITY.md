# Reflections R158. Paired normal tubes have a concave corrected width

This is a one-dimensional variational theorem and its tangent inequality, **not** the missing integrated sign at a rank knot. No differentiability in a chamber parameter, pressure envelope, or choice of focal multiplicity is needed for the concavity.

## 1. Geometric width formula

Let \(b>0\), \(C\ge\gamma/2\ge0\),
\(w_\pm=C\pm\gamma/2,\ W(t)=w_-+\gamma\mathbf1_{t>0}\). Let L be a finite strictly convex \(C^1\) function on \(\mathbb R\), \(L(0)=L'(0)=0\), with \(\lim_{s\to-\infty}L'(s)<0<\lim_{s\to\infty}L'(s)\) (infinite limits allowed). Write \(V=L^*\) for the convex conjugate, \(m=L(-b)>0\), and \(G=V+bt+m\). Thus \(\min G=0,\ G(0)=m,\ G'(0)=b\); the minimum occurs at \(L'(-b)<0\). Set
\[
 Y(L)=\int_\mathbb R W(t)e^{-V(t)-bt}\,dt,\qquad
 \mathcal F(L)=e^{-m}\left(Y(L)-\gamma/b\right).
\]
Then \(\mathcal F\) is **concave in L**, with fixed b and weights. In particular one can interpolate conjugate potentials from two different curvature spectra even if their cutoff endpoints differ. The sign condition is on the two weights themselves, not only on their difference; exchanging the half-axes without also reversing b need not preserve the conclusion if \(w_+<w_-\).

To prove it, for \(z>0\) write \([\ell_z,r_z]=\{G\le z\}\). These are nonempty compact intervals by the dual inequalities at two fixed slopes of opposite sign. Their lengths grow at most linearly in z, so all layer integrals converge. Directly by conjugacy,
\[
 \begin{split}
 R_z:=r_z &=\inf_{\rho>0}\frac{z+L(\rho-b)-m}{\rho},\\
 B_z:=-\ell_z&=\inf_{\rho<0}\frac{z+L(\rho-b)-m}{-\rho},\\
 P_z&=\inf_{\rho\ge b}\frac{z+L(\rho-b)-m}{\rho}.
 \end{split}
\]
These three quantities are concave in L, as infima of affine functions. The positive half-width is
\[
 \big|\{G\le z\}\cap(0,\infty)\big|=(r_z)_+
        =P_z+(m-z)_+/b .
\]
Indeed, when \(z<m\), the constrained infimum is exactly \((z-m)/b\) by \(L\ge0\) and evaluation at b. When \(z\ge m\) slopes in \((0,b)\) cannot improve the value at b. The negative half-width is \(R_z+B_z-P_z-(m-z)_+/b\). Hence layer-cake and \(\int_0^\infty e^{-z}(m-z)_+\,dz=m-1+e^{-m}\) give exactly
\[
 \boxed{\quad \mathcal F(L)=
 w_-\int_0^\infty e^{-z}(R_z+B_z)\,dz+
 \gamma\int_0^\infty e^{-z} P_z\,dz+\gamma(m-1)/b .\quad}           \tag{158.1}
\]
All three terms are concave or affine. This proof works directly with the two half-widths; subtracting only a linear term from the *unnormalized* tube integral would not give this formula.

## 2. Normal application and exact tangent

For any finite nonnegative spectrum \(\kappa\) put
\[
 V_A(t)=t^2/2+\sum_i[t\kappa_i-\log(1+t\kappa_i)],\qquad L_A=V_A^* ,
\]
taking value \(+\infty\) if some \(1+t\kappa_i\le0\). The same convention permits positive real multiplicities on distinct curvatures. These are the normal potentials, since \(e^{-V_A}=e^{-t^2/2}\prod_i\psi(t\kappa_i)\) with \(\psi(y)=(1+y)_+e^{-y}\). In particular \(V_A''\ge1\), \(V_A'\) increases from \(-\infty\) to \(+\infty\) on the positive-density domain, and \(L_A\) satisfies §1, with
\[
 0\le L_A(s)\le s^2/2,\qquad
 m_A\in(0,b^2/2],\qquad
 L_A'(s)=t,\qquad s=t\left(1+\sum_i\frac{\kappa_i^2}{1+t\kappa_i}\right).
\]
There is no need to integrate an ODE to compute the scalar conjugate: at that unique t,
\[
 L_A(s)=t^2/2+\sum_i\{\log(1+t\kappa_i)-t\kappa_i/(1+t\kappa_i)\}.
\]

For a reference spectrum 0 (the subscript labels a reference, not necessarily zero curvature) assume \(\int_{\mathbb R}(1+|V_0'|^2)e^{-V_0-bt}dt<\infty\), integrating only on its positive-density domain. This holds, in particular, for a round node with multiplicity \(j>1\) at its single positive curvature; its left-end density vanishes to order j. Put \(D=L_A-L_0,\ d_*=D(-b)=m_A-m_0\). Then
\[
 \boxed{\quad
 Y_A-\gamma/b\ \le\
 e^{d_*}\left[
       (1-d_*)(Y_0-\gamma/b)
       +\int W(t)e^{-V_0(t)-bt}D(V_0'(t))\,dt
        \right].\quad}                                                \tag{158.2}
\]
There is no multiplicity requirement on A itself. For \(w_->0\), equality requires \(L_A=L_0\).

Indeed test each dual infimum in (158.1) at its optimizing slope for the reference. For the right and left endpoints these are \(\rho=G_0'(t)=V_0'(t)+b\) with \(G_0(t)=z\) on the two sides of its minimum. The respective affine increments are \((D(\rho-b)-d_*)/|\rho|\). Integrating both, \(dz=|\rho|\,|dt|\) cancels the denominator exactly. For \(P_z\), use the right slope when \(z>m_0\) (the part \(t>0\)), and \(\rho=b\) for \(z<m_0\). The latter contributes \(-d_*(1-e^{-m_0})/b\), offset by the affine \(d_*/b\) term in (158.1), both with weight \(\gamma\). Multiplication by \(e^{m_A}\) gives (158.2). Thus no integration by parts through a simple cutoff is implicit.

For strictness, equality when \(w_->0\) requires both unrestricted reference slopes to minimize for A at almost every level. Differentiating the slope quotient there gives
\[
               (s+b)D'(s)=D(s)-D(-b)
\]
throughout each side of \(-b\), by continuity and the change of variables. Therefore D is affine on each side, hence affine everywhere by \(C^1\). Its value and derivative at 0 vanish. For finite spectra this enforces identical positive eigenvalues with multiplicities by differentiating \(V_A=V_0\) and comparing the poles of the rational functions.

## 3. Pressure node consequences and exact remaining sign

In the Gaussian notation \(H=u-b\), let \(m_{\rm vol}\) and \(\mathcal P\) be the actual mass and perimeter (not the conjugate-value m above). Then \(E Y_A\ge[C-\gamma(m_{\rm vol}-1/2)]/\mathcal P\) by the exterior tube and inward nearest-foot inequality. At the pressure node \(x=1/R,\ q_0=1-bx,\ j=q_0/x^2\), take \(V_0=t^2/2+j[xt-\log(1+xt)]\) on \(t>-1/x\). For a discrete minimum of the prices \(C_j\) of R157 use \(\gamma=b\) and \(C=C_j\), so \(Y_0=\gamma/b=1\). If \(j>1\), (158.2) reduces to
\[
 Y_A-1\le e^{m_A-m_0}\int W(t)e^{-V_0(t)-bt}
      [L_A(V_0'(t))-L_0(V_0'(t))]\,dt .                               \tag{158.3}
\]
A nonpositive expectation of the right hand side suffices for roundness at an actual minimizer satisfying \(\mathcal P+b(m_{\rm vol}-1/2)\le C\), by (158.2) strictness and compact convexity. At the T131/T133 two-node secant one instead has \(Y_0=1\) with a potentially different \(\gamma\) and may test either node in (158.2). The sign of this expectation at a general chamber remains unproved. Neither replacing \(e^{m_A-m_0}\) by 1 nor assuming \(Y_0=\gamma/b\) for arbitrary secants is justified.

An exact further reduction is available for upper bounding the varying conjugate in the tangent. Put \(q=\sum\kappa_i^2>0,\ z=\sum\kappa_i^3/q\) and let \(V_{q,z}\) have curvature z with multiplicity \(q/z^2\). Then \(V_A\ge V_{q,z}\), hence \(L_A\le L_{q,z}\), by applying Jensen to \(\log\psi(t\kappa)/\kappa^2\) under weights \(\kappa_i^2/q\) on the common positive domain (the left domain for A extends no farther than that for z). Its optimizer in s is the root with \(1+zt>0\) of \(zt^2+(1+q-sz)t-s=0\). More sharply at \(t_A=L_A'(s)\),
\[
 L_{q,z}(s)-L_A(s)\ \ge\
 \sum_i\kappa_i^2(\kappa_i-z)^2\,t_A^4
  \int_0^1\frac{r^3\,dr}{(1+t_A rz)^2(1+t_A r\kappa_i)} .
\]
This follows by testing \(L_{q,z}\) at \(t_A\) and using the exact reciprocal tangent remainder as in (157.2). It is nonnegative on both sides, with no mismatched-support convention needed.

## Coordinator check and signed-spectra extension

The width proof and (158.2) actually allow arbitrary real finite principal spectra in the normal potentials (also nonnegative real multiplicities). Use the open intersection of all \(1+t\kappa_i>0\), which contains zero. At each finite endpoint the appropriate signed first derivative diverges, and \(V_A''\ge1\) everywhere. Hence the conjugate is finite strictly convex \(C^1\) on the line with the stated normalizations, even when both endpoints are finite. The reciprocal Jensen step is valid for signed \(\kappa_i\) since any common-domain \(t\) also has \(1+tz>0\) for the curvature-weighted mean \(z\). This extends the **pointwise functional**, not any convexity or global minimizer theorem. When both sides may have normal crossings, the normal-tube lower on the weighted total still uses nearest-foot upper bounds on the two true volumes; exact exterior volume is no longer asserted. No integrated sign at a knot verified.
