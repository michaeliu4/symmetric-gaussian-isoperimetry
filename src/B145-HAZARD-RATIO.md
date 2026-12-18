# B145. The equal-hazard inverse radius grows at least twice as fast as pressure

For the T133 kernel \(D(c,b)=\int_0^\infty e^{-bt-t^2/2-(1-bc)I_c(t)}\,dt\), \(I_c(t)=\int_0^t r/(1+cr)\,dr\), suppose \(0<c\le b\le .25\). Then
\[
 D_b+2D_c<0 .
\]
If \(b\le.22\), the sharper \(D_b+2.19D_c<0\) holds. Consequently along an actual T133 equal exterior hazard where \(c=x(b)\) and \(x\le b\), \(dx/db>2\) (or \(>2.19\) throughout \(.20\)–\(.22\)). This gives a **coupled** upper bound \(y=a/b<x(b)/b\le[x_k-\kappa(b_k-b)]/b\), \(x_k=1/R_k(\tau)\), whenever the segment up to \(b_k\) is inside the chosen pressure aperture. When it is not, one may stop at any intermediate endpoint \(b_*\) with its corresponding \(x(b_*)\). No curvature sign or pressure exclusion follows by itself.

**Proof.** Put \(w=\sqrt{2I_c(t)}\), \(J=dt/dw=w/t+cw\). As in S98zza,
\[
 w+cw^2/3\le t\le w+cw^2/2 .
\]
The lower function is a subsolution by \(1/(1+r)\ge1-r\); the upper follows by \(J\le1+cw\) since \(t\ge w\). In particular \(J\ge1\). Differentiating the exact expression \(J=w(1+ct)/t\) gives
\[
 (\log J)'=1/w-w/t^2\le c
\]
by the upper bound on t and \(1-(1+r/2)^{-2}\le r\). It follows that
\[
 H(w)=e^{-bt-(t^2-w^2)/2}J
\]
is nonincreasing: \((\log H)'=-bJ-(tJ-w)+(\log J)'\le-b+c\le0\) since \(tJ-w=ctw\ge0\).

As in R237, \(A_c(t)=\int_0^t r^2/(1+cr)^2\,dr\le w^3/3\), from \(t/(1+ct)\le w\), obtained by comparing derivatives of the squares. The derivative \(D_b+\kappa D_c\) integrates against the original kernel the quantity
\[
 -t+(c+\kappa b)I_c(t)+\kappa(1-bc)A_c(t)
 \le -w+(c/6+\kappa b/2)w^2+(\kappa/3)w^3.
\]
The normalized \(w\)-weighted integration measure is proportional to \(w e^{-(2-bc)w^2/2}H(w)\). Its first and second moments are no larger than for the untilted Rayleigh law, since \(H\) is decreasing; these are respectively \(\sqrt{\pi/[2(2-bc)]}\) and \(2/(2-bc)\). For \(p\ge b\) the resulting upper derivative per positive weighted mass is therefore
\[
 -1+p(1/6+\kappa/2)\sqrt{\pi/[2(2-p^2)]}
       +\frac{2\kappa}{3(2-p^2)}<0 .
\]
Use \(p=.25,\kappa=2\) or \(p=.22,\kappa=2.19\); exact comparisons follow by squaring with \(\pi<3.14159266\). Since \(D_c>0\), implicit differentiation gives the claimed speed. The upper bound on y follows by integrating from b to the k-endpoint, using \(a<x(b)\) from T133. This extends the slope-one mechanism used in B142 but is independent of its exact scalar witness rows.


Internal cold pass: Reflections verified the Rayleigh tilt and both signs. R240 strengthens the speed later.
