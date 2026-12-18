# Rank R131. An anisotropic Simons potential improving the diffuse Kato bound

Use the S98g setup: smooth compact centrally symmetric convex boundary with Gaussian stationarity in the convex orientation H=u−b, ordinary even volume stability, and normalized Gaussian surface expectation E. Put \(s=|A|>0,\ q=s^2,\ D=\Delta-X^\top\cdot\nabla\), so \(DA=(1-q)A-bA^2\). Define
\[
 a=A/s,\quad M=\|a\|_{\rm op}^2,\quad \chi={\rm tr}\,a^3,\quad z={\rm tr}\,a^4,\quad w={\rm tr}\,a^5,\quad x=s^{1/4},\ y=Ex,\ \delta=q-1+bs\chi.
\]
For any of the following rows \((m,c,g)\), if \(M\le m\) everywhere then
\[
 E x^2[(1+cz)\delta+8c b s(w-\chi z)]\ \ge\ g E(1+q)(x-y)^2. \tag{131}
\]
The rows are \((.10,.30,21.8),(.15,.38,21.8),(.16,.40,21.9)\). This is a drift estimate, not a half-mass conclusion alone. In (131) the additional pressure term is controlled by \(0\le w-\chi z=E_\alpha[(a-\chi)^2(a+\chi)]\le(\sqrt m+\chi)(z-\chi^2)\) for the law on the principal entries \(a_i\) with weights \(\alpha_i=a_i^2\).

Take \(F=s^{1/2}(1+c z)\). On integrating \(DF\), the LHS of (131) equals \(2E D_A^2 F[\nabla A,\nabla A]\) by homogeneity and \(D_A z:A^2=4s(w-\chi z)\). For symmetric variation B in an orthonormal principal frame put \(v=a:B,\ W=a^3:B,\ G=\sum_{ij}(a_i^2+a_i a_j+a_j^2) B_{ij}^2\). Then
\[
 s Dz[B]=4(W-zv),\qquad s^2D^2z[B,B]=4G-32vW+(24v^2-4|B|^2)z.
\]
Consequently
\[
 2s^{3/2}D^2F[B,B]=(1-7cz)|B|^2+8cG-(3/2-(77/2)c z)v^2-56c\,vW.
\]
We claim that summing over \(B=T_k\) for the totally symmetric \(T_{ijk}=\nabla_k A_{ij}\) gives at least \((g/16)\sum_k v_k^2=g s^{3/2}|\nabla x|^2\); integration and ordinary stability of \(x-y\) give (131).

For fixed k put \(p_i=a_i^2,\ r=p_k,\ t_i=T_{iik}\). Triples with three distinct indices have nonnegative cost. Collect permutations of each \((i,i,k)\), i≠k, into the k-th estimate; include the pure kkk entry. The positive diagonal coefficients are \(A_0=1-7cz+24cr>0\) for i=k, and at least \(B_0+40c p_i,\ B_0=3-21cz+16cr>0\) otherwise (drop \(16c a_i a_k\)). Complete squares using \(6v^2+56c vW=2v\sum_i a_i(3+28c p_i)t_i\), \(v=\sum_i a_i t_i\); it suffices to show
\[
 r(3+28cr)^2/A_0+\sum_{i\ne k} p_i(3+28c p_i)^2/(B_0+40c p_i)
 \le D_0:=9/2-g/16+(77/2)c z.
\]
The function \((3+28c p)^2/(B_0+40c p)\) is convex, so take its chord on [0,m]. Set \(h=(z-r^2)/[m(1-r)]\in[0,1]\). The LHS is bounded above by
\[
 r(3+28cr)^2/A_0+9(1-r)(1-h)/B_0+(1-r)h(3+28cm)^2/C_0,\qquad C_0=B_0+40cm.
\]
Multiply the difference by \(A_0B_0C_0\), substitute \(r=m R,\ z=r^2+m(1-r)h\). This produces one polynomial of bidegree (8,4) in \(R,h\in[0,1]\). With monomial coefficients \(d_{ij}\), the degree-(8,4) Bernstein coefficients are \(\sum_{ij} d_{ij}\binom{\ell}i\binom{k}j/(\binom8i\binom4j)\) at index \((\ell,k)\), all positive by expansion. The minima, respectively, are 391358522943/10¹², 3496428287739/(8·10¹²), 1256674851/7812500000. See rank-R131.py and rank-R131.out for a rational replay of these three expansions, without subdivision.

**Internal review.** The coordinator checked the tensor Hessian and Codazzi grouping, dropped mixed term sign, chord convexity, and all three exact coefficient sets. This improves the separate drift term only; a matching pressure absorption is still needed for an enlarged aperture.
