# G207a. The cubic is a real-spectrum pencil, including angular weights

Use G207/V182 notation in this note only: \(t=S_i,\ z=t^2,\ p=1-z>0\), \(r_j=S_j\ (j\ne i)\) with \(S=A/s,\ s=|A|\), \(x=\operatorname{tr}S^3\). Normalize a singleton by \(v_j=C_{ijj}\) as in V93. Write
\[
 W=\sum_{j\ne i}r_jv_j,\quad Z=\sum_{j\ne i}r_j^2v_j,
 \quad g=\partial_i s=t v_i+W,\quad \delta=Z-tW .
\]
Thus \(s\partial_i x=3[(t-x)g+\delta]\). For a positive smooth weight \(w=w(s,x)\), set
\[
 k=2-s w_s/w,\qquad u=3w_x/w,\qquad \ell=k-u(t-x).
\]
Under V93's integration hypotheses, apply the Gauss identity *once* with w. At the singleton the differentiated weight contribution replacing V93's \(-ktg\delta\) is exactly
\[
              -\ell t g\delta+u t\delta^2 .                 \tag{207a.1}
\]
Indeed it is \(t\delta\) times \(s\partial_i\log(w/s^2)\). The all-distinct summand is unchanged apart from its factor w. Any estimates on the resulting quadratic form, including a price depending on the singleton's eigenvalue, are used after this integration. The sign in (207a.1) matters: a weight increasing in x contributes a positive square, however its other effect changes k to \(\ell\).

## 1. The same two-atom envelope

For \(c\ge1/3,\ D_r=3c-z+4tr>0\), minimize in \(v_i\) as in V93 and divide by p. In the V182 law with weights \(r_j^2/p\), the extra square in (207a.1) is \(utp[\mathbb E(r-t)Y]^2\), \(Y=v_j/r_j\). Zero r slots have only positive diagonal D and are harmless. The two-dimensional test matrix whose quadratic is subtracted has evaluation on \((1,r)\) given by \(B_r/c\), where
\[
 B_r=c^2+c[1+(1-\ell)z+\ell tr-utp(r-t)^2]
         +z[1-\ell z/2+(\ell/2)tr]^2 .
\]
Its determinant is
\[
 -\frac{p(c+z)}c\,\left(\frac{\ell^2z}4+u t(c+1)\right).
\]
These follow either by completing \(c v_i^2\) in the divided form or by subtracting \(utp(-t,1)^{\mathsf T}(-t,1)\) from V93's 2-by-2 matrix at k equal to \(\ell\). V182's support ellipsoid ordering still applies, even for an indefinite matrix: there is no k or u in the ellipsoid at fixed c. In particular the two-atom law \((h,R)\), probabilities \(1-\eta,\eta\), suffices as before. With \(\mu=(1-\eta)h+\eta R\), the determinant polynomial after multiplying by c becomes
\[
 P(c)=cD_hD_R-(1-\eta)D_RB_h-\eta D_hB_R
     -p(c+z)\!\left(\frac{\ell^2z}4+u t(c+1)\right)(\mu-h)(R-\mu).
\]
For a general signed u do **not** use a nonnegative determinant alone to infer positivity.

## 2. Why the largest root governs the answer

Choose \(b=(\sqrt{1-\eta},\sqrt\eta)\), \(r=(h,R)\), and set \(y=(\sqrt{1-\eta}Y_h,\sqrt\eta Y_R)\). The quadratic before eliminating \(v_i\), divided by p, is exactly
\[
 \begin{split}
 Q_c={}&c v_i^2-
 [2t(1+c-\ell z/2)b\cdot y+\ell z(br)\cdot y]v_i
 +\sum D_{r_j}y_j^2\\
 &-(1+c-\ell z)p(b\cdot y)^2-\ell tp(b\cdot y)((br)\cdot y)
 +utp[(br-tb)\cdot y]^2 ,
 \end{split}
\]
where br is coordinatewise. The extra coordinate at a zero atom probability simply carries its positive diagonal D. By the Schur complement \(\det Q_c=P(c)\). But its coefficient of c is the positive definite form
\[
 (v_i-t b\cdot y)^2+3|y|^2-(b\cdot y)^2
\]
of determinant 6. Thus \(P\) is a real-rooted cubic with leading coefficient 6. The required cost on the moment relaxation with floor \(1/3\) is exactly the larger of \(1/3\) and the **largest root**. The same proof works when the weight is merely locally Lipschitz provided the chain rule in (207a.1) holds along the boundary.

Any positive upper start \(c_0\) with \(Q_{c_0}\succeq0\) and \(c_0\ge1/3\) gives monotone certified upper bounds by Newton steps from above, stopped at \(P(c_i)=0\) or the floor. Indeed for a point above all roots \(\lambda_j\),
\(P/P'=1/\sum_j(c-\lambda_j)^{-1}\le c-\max_j\lambda_j\).
A crude universal start is \(6(1+|\ell|+|u|)\): \(|Q_0|\le(3+3|\ell|+4|u|tp)(v_i^2+|y|^2)\) by Cauchy, \(4tp\le2\), and the c-coefficient dominates half the Euclidean square. For \(u=0,\,0\le k\le4\), V93 gives sharper initial bounds. No claim is made here that the optimal radial or angular weight is fixed independently at each spectrum; the weight is chosen once on the whole surface.
