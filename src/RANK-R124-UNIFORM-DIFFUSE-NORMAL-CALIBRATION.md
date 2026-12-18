## R124. A uniform diffuse normal calibration, independent of the number of near-flat directions

**Theorem.** Some absolute \(\epsilon>0\) has the following property for every \(d\). Let a smooth compact convex body in \(\mathbb R^{d+1}\) be stationary for Gaussian perimeter at its mass, with outward shape operator A and \(H=u-b,\ u=X\cdot\nu,\ 0\le b<\epsilon\). Assume just
\[
     |s-1|<\epsilon,\qquad \|A\|_{\rm op}<\epsilon
     \quad\text{everywhere},\qquad s=\sqrt{\operatorname{tr}A^2}.
\]
Write \(m=\gamma(K), P=P_\gamma(K)\), and put
\[
 C_j(b)=\rho_{j+1}(R_j)+b(F_{j+1}(R_j)-1/2),\qquad R_j-j/R_j=b,\qquad
 C=\min_{1\le j\le d} C_j(b).
\]
Then \(P+b(m-1/2)\ge C\). Equality requires a centered sphere at a minimizing rank. This uses neither an even stability hypothesis nor symmetry itself. Smallness is uniform in dimension, with **no prescribed active rank, individual principal-curvature lower bound, or alignment assumption**. The central restriction is pointwise diffuseness, not mean-square control; this is not yet a global solution or a replacement of V43 for arbitrary stable chambers.

Here and below \(E\) denotes normalized Gaussian boundary average. Define
\[
  a=A/s,\quad x=\operatorname{tr}a^3,\quad
  V=\operatorname{tr}a^4-x^2,\quad \delta=s^2-1+b s x.
\]
In particular \(d^{-1/2}\le x\le\|a\|_{\rm op}\). For the normal test use
\[
 Y(A)=\int_{\mathbb R}(C+(b/2)\operatorname{sgn} t)e^{-bt-t^2/2}
                    \prod_i \psi(t\kappa_i)\,dt .
\]
The multiplier of the product is positive uniformly on \(1\le t\le2\): for instance \(C_j(b)\ge C_j(0)-b/2\) by the stationary maximum in the radius, and \(C_j(0)\to1/\sqrt\pi\) by Stirling. The ordinary two-sided nearest-foot comparison of V43 gives
\[
 P+b(m-1/2)\ge C+P(1-EY).
\]
We prove \(EY\le1\) by a potential depending only on s and x.

**1. A scalar interpolation error payable by the angular variance.** At any nonnode x between adjacent nodes \(\ell_{k+1},\ell_k\), \(\ell_i=i^{-1/2}\), one has
\[
           (x-\ell_{k+1})(\ell_k-x)\le V.                     \tag{124.1}
\]
Indeed minimize \(y=\sum a_i^4\) with the fixed second and third moments in the nonnegative orthant. Restrict to the positive entries of a minimizing tuple. Unless all positive entries are equal, the constraints are regular. Their multiplier equation \(4a^2=2\lambda+3\mu a\) leaves at most two values \(A_0>B_0>0\), and a repeated smaller value is impossible: the tangent splitting \(+1,-1\) in that pair has negative constrained Hessian since the diagonal second derivative there is \(4B_0(B_0-A_0)\). As in R116, the remaining tuple is k copies of \(A_0\) and one \(B_0\). On that arc \(dy/dx=4(A_0+B_0)/3\) and \(d^2 y/dx^2=-4(k A_0-B_0)/(9k A_0 B_0(A_0-B_0))<0\). Hence \(y\) lies above the secant of the squared node values, proving (124.1).

For \(v\) near zero put
\[
 Z(s,v;b,c)=\int_{\mathbb R}(c+(b/2)\operatorname{sgn}t)
       e^{-bt-t^2/2}\psi(svt)^{1/v^2}\,dt ,
\]
with the Gaussian limiting factor \(e^{-s^2t^2/2}\) at zero. Write \(\operatorname{lin}_x\) for affine interpolation between the indicated adjacent nodes in v, or evaluation at a node. [Rank R120](RANK-R120-DISCRETE-NORMAL-INTERPOLATION-WITH-VARIANCE.md) gives
\[
    Y(A)\le \operatorname{lin}_x Z(s,v;b,C)-c_1 V              \tag{124.2}
\]
for an absolute \(c_1>0\). In fact the gain on \(1\le t\le2\) alone suffices: in (120.1) with argument \(st\), \(\lambda\) has a uniform positive lower bound and both nodal products dominate \(e^{-s^2t^2/2}\), while \(0\le V\le1\). The nodal ranks do not exceed d.

**2. A smooth multiplier tracking every nodal tangency.** Put \(s_*(v)>0\) at the root \(s_*^2+bvs_*=1\), and choose \(c_*(v)\) by \(Z(s_*(v),v;b,c_*(v))=1\). The latter is a nonsingular affine equation. At \(v=\ell_j\) one has \(s_*=\sqrt j/R_j\) and \(c_*=C_j(b)\) by the exact sphere identity. Define
\[
 L(v)=-\frac{Z_s(s_*(v),v;b,c_*(v))}{2s_*(v)+bv},\qquad
 w(s,v)=L(v)\,(s/s_*(v))^{-7/8},\qquad
 F(A)=\int_1^s w(t,x)\,\frac{dt}{t}.
\]
All scalar functions are smooth with uniformly bounded derivatives through order two for \(s\) near one and \(v,b\) small. For Z through any fixed finite order, take the proof of V43 (43.3): on \(|svt|\le1/2\) use the regular integral formula for the exponent; otherwise \(|1/v|\le2s|t|\), and at the moving cutoff the exponent \(1/v^2\) is larger than the required derivative order by shrinking the neighborhood. Powers and logs of \(1+svt\) in the differentiated integrand are absorbed by the vanishing product near the cutoff or by Gaussian domination elsewhere. At \(v=b=0,\ c_*=1/\sqrt\pi\), \(Z=\sqrt{2/(1+s^2)}\), \(Z_s(1)=-1/2,\ Z_{ss}(1)=1/4,\ L(0)=1/4\). Evenness in v there gives \(L'(0)=0\).

For \(g(s,v)=w(s,v)(s^2-1+bsv)\) the scalar
\[
 1-Z(s,v;b,c_*(v))-g(s,v)
\]
vanishes to order two in s at \(s=s_*(v)\) by construction. Its second derivative at \(s=1,v=b=0\) is
\[
      -1/4-2(1/4)-4(-7/32)=1/8>0.
\]
Consequently on a fixed neighborhood, at every participating node,
\[
 1-Z(s,v;b,C)\ \ge\ g(s,v)+c_2(s-s_*(v))^2+c_2(c_*(v)-C)
\]
with absolute \(c_2>0\), since \(Z_c\) stays positive. But \(g_{vv}\to0\) uniformly as \(|s-1|+b+|v|\to0\). Thus \(|\operatorname{lin}_x g-g(s,x)|=o(1)V\) by (124.1) and the interpolation remainder, where the little-oh tends to zero with the chosen neighborhood. The adjacent nodes used here are small since \(\ell_k\le\sqrt2 x\). Combining the last estimates gives
\[
 1-Y\ \ge\ w(s,x)\delta+\tfrac12c_1 V+
     c_2\operatorname{lin}_x[(s-s_*(v))^2+c_*(v)-C].          \tag{124.3}
\]

**3. Codazzi coercivity.** Apply the drift \(D=\Delta_\Sigma-X^T\cdot\nabla_\Sigma\) to the scalar F of the curvature tensor A. Simons' identity \(DA=(1-s^2)A-bA^2\) and
\(\langle D_Ax,A\rangle=0,\ \langle D_Ax,A^2\rangle=3s V\) give the exact equality
\[
       E[w\delta+3b s F_x V]= E\,D_A^2 F[\nabla A,\nabla A].    \tag{124.4}
\]
All tensor derivatives here are fiber derivatives; \(F_x\) denotes the partial in the scalar x. In a principal orthonormal frame let \(T_{ijk}=\nabla_k A_{ij}\), totally symmetric. The pure s part of the Hessian is exactly
\[
 \frac{w}{s^2}\left(|T|^2-\frac{23}{8}\sum_k(a:T_k)^2\right).
\]
By the symmetric-tensor Codazzi inequality, \(\sum_k(a:T_k)^2\le(1+2\|a\|_{\rm op}^2)|T|^2/3\): in the kth repeated-index block use weights \(1+2[i\ne k]\) on \(T_{iik}^2\). Thus this term controls a positive constant times \(|T|^2\) because \(23/24<1\). Remaining Hessian terms are \(o(1)|T|^2\) dimension-freely: \(F_x,F_{xx}\to0\) by the short integration interval, \(F_{sx}\to0\) by \(L'(0)=0\) at \(b=0\), and the first two derivatives of \(x=\operatorname{tr}(A/s)^3\) are uniformly bounded in Frobenius norm for \(s\ge1/2\), by Cauchy in the trace. Also \(|3b s F_x|<c_1/4\) on shrinking the neighborhood. Insert (124.4) in the average of (124.3). This proves the claim, quantitatively retaining positive multiples of \(E|\nabla A|^2,\ EV\), and both interpolated scalar deficits. Equality forces parallel shape and equal positive principal values; a compact convex full-dimensional hypersurface cannot contain a parallel flat direction, since its complete geodesic would be an ambient straight line. The remaining sphere is centered by stationarity.

**Scope.** The argument is local only in the two scalar guardrails \(s\approx1,\ \|A\|_{\rm op}\ll1\); it is not a local graphical assumption. It works through arbitrary rank interchange, including equality of adjacent benchmark costs. A global proof by this method still needs to remove the pointwise guardrails or absorb the complementary curvature region by a separate integral inequality.

**Independent internal check:** Variations and the coordinator cold-read the result, including the secant-versus-variance inequality, scalar double tangencies, uniform dimension-free Codazzi Hessian coercivity and the centered equality case. Removing the pointwise diffuse guardrails is still open.
