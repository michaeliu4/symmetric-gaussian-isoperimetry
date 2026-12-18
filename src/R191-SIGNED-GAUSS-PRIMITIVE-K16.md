# R191. One compression for Gauss and the normalized primitive

Use V93's unit-weight Gauss form \(\mathcal P\) (\(E\mathcal P=-EG\)), the normalized V120 derivative form in R190, and \(\alpha=A/s,\ x={\rm tr}\,\alpha^3,\ \chi={\rm proj}_{[1/4,1/\sqrt{15}]}x\). Put \(K=\sum_i|s\nabla_i\alpha|^2,\ N=\sum_i{\rm tr}\,\alpha(s\nabla_i\alpha)^2\), \(a_0=.04675,\ e=.38(1/\sqrt{15}-\chi)\). On \(x\le1/\sqrt{15}\) with at most 48 principal slots, **pointwise on each Codazzi block**,
\[
 c K + a_0\mathcal P -e(6N-3xK)\ \ge0 .                                   \tag{191.1}
\]
Here c can be chosen as
\[
 \begin{array}{ll}
 .022 &\text{on distinct triples},\\
 .0239+.0745t^2-.085t^3 &\text{on singleton i},\quad t=\alpha_i,\\
 .0282 &\text{alternatively on a singleton with } t\le.30 .
 \end{array}
\]
The singleton polynomial increases up to .56 and ends at .03233584. The dimension hypothesis holds on the 16/17 pressure strand from R188 alone.

Thus the full derivative target \(.006EK+.04675EG\) plus the adverse angular derivative from the .38 primitive is paid in these blocks by respectively \(.028K,\ (.0299+.0745t^2-.085t^3)K\le.03834K\), or \(.0342K\) when eligible, **leaving the whole** \(.38{\bf1}_{1/4<x<1/\sqrt{15}}s^2|\nabla x|^2\) for V176. Do not also subtract V176's .00834 or R190's .006375. Above the stated angle the primitive derivative in question vanishes; use V180 or V181 there. All these block choices occur after the single constant-weight Gauss integration by parts. No transfer of a hinge, scalar or other pressure sign is assumed. The estimate is a simplified sufficient alternative to T187 when hinge terms are handled separately.

## The compression

Write \(h=.56\). Every principal fraction satisfies \(t<h\) since \(x\ge t^3+(1-t^2)^{3/2}/\sqrt{47}\) and this lower bound increases from more than .25856 at h. For distinct triples \(\mathcal P\ge-K/3\), and every off-diagonal square has \(N\)-coefficient at most \(x/2+.330\) times its K-coefficient by (190.2). Thus \(a_0/3+1.98(.003116)<.022\) suffices.

For a singleton i set \(r_j=\alpha_j\) off i, \(p=1-t^2\) and \(m=(x-t^3)/p\). We have
\[
 .120<\sqrt{p/47}\le m\le.265,
\]
the last because \(t^3+.265p\ge .265-4(.265)^3/27>1/\sqrt{15}\). Use \(v_0=\nabla_i A_{ii},v_j=\nabla_i A_{jj}\), \(R=\sum r_jv_j,\ Z=\sum r_j^2v_j,\ g=tv_0+R\). Codazzi with V93 gives
\[
\begin{split}
 K_i&=v_0^2+3\sum v_j^2-g^2,\\
 \mathcal P_i&=t^2v_0^2+\sum(4tr_j-t^2)v_j^2-g^2-2g(tZ-t^2R),\\
 N_i&=tv_0^2+\sum(t+2r_j)v_j^2-2g(t^2v_0+Z)+xg^2 .
\end{split}
\]
For \(N_i\), the two off-diagonal permutations give \((t+r_j)v_j^2\), in addition to the diagonal \(r_j(v_j-r_jg)^2\). This is why the two charges can be combined before any estimates.

Let \(H=c+3ex,\ J=H+a_0+6ex,\ D(r)=3H+a_0(4tr-t^2)-6e(t+2r)\), and
\[
 l_0=6et^2,\quad l(r)=a_0(t^2-tr)+6er .
\]
The left side is
\[
 (H+a_0t^2-6et)v_0^2+\sum D(r_j)v_j^2-Jg^2+
 2g(l_0v_0+\sum l(r_j)r_jv_j).
\]
Here \(D>0\) already by \(3(.0239)-a_0h^2-18(.003116)h>0\). At a given off-axis energy \(\sum Dv_j^2\le1\), the directional support of \((R,Z)\) in the direction \((u,v)\) is
\[
 \left[\sum r_j^2(u+vr_j)^2/D(r_j)\right]^{1/2}.
\]
The integrand after the factor \(r_j^2\) is quadratic-over-positive-affine, hence convex. Use its secant on \([0,h]\), replacing the mass by \(d_1=p(1-m/h),d_2=pm/h\) at \(r=0,h\). As in V181 this enlarges the whole image ellipsoid, independently of the signs of the remaining terms. Thus we need only a three-coordinate form; this is not an assumption on eigenvalue multiplicities.

## Endpoint signs

Use coordinates \((v_0,z_1,z_2)\) with \(R=z_1+z_2,\ Z=hz_2\), energy \(D(0)z_1^2/d_1+D(h)z_2^2/d_2\). Write \(b=(t,1,1),\,l=(l_0,l(0),l(h)),\,d_0=1\). Multiply each column j of its symmetric matrix by positive \(d_j\); leading minors retain their signs. The resulting matrix is
\[
 {\rm diag}(H+a_0t^2-6et,D(0),D(h))+
    \big((l_ib_j+b_il_j-Jb_ib_j)d_j\big)_{i,j=0}^2 .
\]
Check the two endpoints \(e=0,.003116\); the symmetric form is affine in e, and the actual maximum is below .003116. Use \(t=T u,\ m=.120+.145v,\ x=t^3+pm\) on the whole unit square, with T=.56 for the polynomial choice and T=.30 for the constant choice. Ordinary tensor Bernstein expansion in each minor's own bidegree has the following strict coefficient lower bounds for orders one to three, taking both e endpoints:
\[
 \begin{array}{c|ccc}
 T=.56&.01843&.000258&2.15\cdot10^{-7}\\
 T=.30&.02199&.000316&1.36\cdot10^{-7}
 \end{array}
\]
These small polynomial signs are reproduced exactly by R191.py, without subdivision. Explicitly replace every power \(u^iv^j\) in bidegree \((M,N)\) at coefficient \((k,l)\) by \(\binom{k}i\binom{l}j/(\binom M i\binom N j)\). Positivity gives (191.1) by the leading-minor criterion.