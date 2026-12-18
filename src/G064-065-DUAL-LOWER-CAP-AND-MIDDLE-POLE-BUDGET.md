# G64. The signed primitive of the dual body is a convex lower cap

Continue the strictly triaxial, smooth, strictly positively curved rank-three setting of G59–63, using S27–30 and [the convex dual of R070](R070-DUAL-BODY-AND-GAUSSIAN-PRODUCT-STABILITY.md). In this section \(w=e^{-t/2}\) instead of the volume product notation in G59; \(a=t/2,\ G=t-u^2\). Let \(dy=w(H\,dx-d\nu)\) be the odd dual immersion of R67, with even support \(g=y\cdot\nu>0\). It inherits all the coordinate reflection symmetries by uniqueness of the odd primitive. In particular each \(y_i\) is strictly positive on \(\nu_i>0\), by strict convexity of the dual and its reflection symmetry. Define
\[
 Y=y-wH x+w\nu,\qquad dY=\nu\,dw-x\,d(wH).
\]
Thus
\[
 dY_i=w x_i[(H-v_i)da-du].                                    \tag{64.1}
\]
On the open mirror \(j\ne i\), \(du=(H-v_j)da\) since \(X\) is a principal direction transverse to the inactive axis. On the mirror \(i\), \(Y_i=0\). Write \(u_1<u_2<u_3\) for the positive pole radii. On an edge joining poles \(i,k\) the coordinate \(a\) increases strictly from the smaller pole to the larger: \(du/da>0\) and \(u\) is strictly monotone. Therefore on it \(dY_i=w x_i(v_j-v_i)da\) for the missing index \(j\). Starting at pole \(k\) yields \(Y_1,Y_3>0\) and \(Y_2<0\) on each edge where the respective coordinate is active, including the relevant terminal poles. In the open octant \(a,u\) are independent coordinates and \(Y_{i,u}=-wx_i<0\), so no interior extremum can spoil these signs. In particular
\[
          v_2<H
\]
wherever \(x_2>0\), because \(w(H-v_2)x_2=y_2-Y_2>0\). This is also true on the missing mirror itself by positive meridian curvature there.

For each interior \(t\) between the extreme squared radii, the corresponding closed level arc runs from the 13 face (least \(u\)) to the 12 or 23 face (greatest \(u\)), or to the middle pole. To see this, use the strictly monotone boundary values and the absence of interior critical points as in S28, this time for \(t\); no closed component is possible. Along that arc
\[
 \frac{\partial x_i}{\partial u}\bigg|_t=\frac{(JX)_i}{G\eta}.
\]
Thus \(x_2\) increases and \(x_1,x_3\) decrease; in particular, writing the lower endpoint support as \(u_-(t)\),
\[
       -Y_2=w\int_{u_-(t)}^u x_2(t,s)\,ds
             <w x_2(t,u)\,[u-u_-(t)]
\]
away from the starting point. Analogous upper-endpoint formulas hold for \(Y_3\) below the middle level and \(Y_1\) above it.

**Metric and support.** The immersion in \((a,u)\) has
\(Y_a=w(Hx-\nu),\ Y_u=-wx,\ Y_a\times Y_u=w^2 JX\). Hence its unsigned area element is \(w^2\sqrt G\, da\,du\), and its normal \(f=JX/\sqrt G\) ranges diffeomorphically over the signed open octant \((+,-,+)\) by S28. Its metric in \((w,F=wH)\) is \(dw^2-2u\,dw\,dF+t\,dF^2\) (also observed independently by Rank). The curvature has absolute value \(1/(w^2G^2)\) by G60 and \(da\,du=G|\eta|\,dA_x\). It is positive: in the oriented source frame \(e=X/\sqrt G,f\), \(\det d(a,u)=G\eta<0\); the determinant of \(df\) in the target frame \(e,\nu\) is \(-\eta/\sqrt G>0\) and \(e\times\nu=-f\), yielding matching orientations. Further
\(Y_{uu}\cdot f=-w/(\sqrt G\eta)>0\).
Thus \(q_*(f)=Y\cdot f=y\cdot f\) is a strictly positive lower support with
\[
 -(\nabla^2_S q_*+q_* I)\succ0,\qquad
 \det(-\nabla^2_S q_*-q_* I)=w^2G^2.
\]
Indeed \(\nabla_S q_*+q_* f=Y\), and the tangent derivative of \(Y\) in normal coordinates is negative definite by the second form sign just proved. The one-homogeneous extension of \(q_*\) is concave on the octant, hence \(q_*(f)\le f\cdot Y(f')\) for any two interior directions. Taking limits of \(Y\) at the three poles gives
\[
 0<q_*(f)\le\min_i S_i |f_i|,\qquad
 S_i=|Y_i(\text{pole }i)|.
\]
In particular \(q_*\) vanishes continuously on all three edges and is Lipschitz by the bounded immersion. The trace inequality gives \(-(\Delta_S+2)q_*\ge2wG\). For instance, as suggested by the lead, multiplying by \(\varphi=|f_1f_2f_3|\) gives
\[
 \int wG\,\varphi\,dA_f\le 5\int q_*\varphi\,dA_f
                  \le 5\int \varphi\min_i S_i|f_i|\,dA_f .
\]
This follows from \(-\Delta_S\varphi=12\varphi\) and zero traces; one can first use compact nonnegative tests approaching \(\varphi\) in \(H_0^1\) by cutting off at distance \(\epsilon\) from the edges, since \(\varphi=O(\epsilon)\) in that strip. These integral conditions alone do not exclude a triaxial chamber.

## G65. A middle-pole budget, and the first remaining implication at disk contact

Put \(w_2=e^{-u_2^2/2},\ H_2=u_2-b,\ g_2=g(e_2)\). On the middle radial level \(t=u_2^2\), the coordinate \(r=x_2\) increases from zero to \(u_2\). By G64 and integration by parts,
\[
 0<S_2=w_2(u_2H_2-1)-g_2
       =w_2\int_0^{u_2}[u_2-u(r)]\,dr .                       \tag{65.1}
\]
This gives \(u_2 H_2>1+g_2/w_2\); the T81 mixed-body lower bound \(g_2\ge u_2^2\min_\Sigma(wK)\) also applies. If \(\beta=x_1^2/(x_1^2+x_3^2)\) and \(p=d_{23}/d_{13}\), the arc satisfies \(d x_1^2/d r^2=-p\), \(d x_3^2/d r^2=-(1-p)\) from the two linear constraints \(dt=0,\ \nu\cdot dx=0\). Thus \(\beta\) is the average of \(p\) over the remaining squared-coordinate interval \([r^2,u_2^2]\). The integrand of the last budget is \(G/(u_2+u)\), where
\[
 G=(u_2^2-r^2)d_{13}^2\big[u_2^2\beta(1-\beta)+r^2(\beta-p)^2\big]
\]
by the cross-product formula of G60.

Alternatively choose **any fixed** \(\beta\in[0,1]\), and take the meridian of the body in the half-plane \(x_1^2:x_3^2=\beta:1-\beta\) of the closed octant. With \(r=x_2,\ s=x_1^2+x_3^2,\ a=(s+r^2)/2,\ T=\beta v_1+(1-\beta)v_3,\ V=\beta(1-\beta)(v_1-v_3)^2\), the radius is a graph on \(0\le r\le u_2\) by convexity and the signs of the normal; \(s\) extends smoothly to the pole by positive curvature and parity. Then
\[
 g_2+w_2=\int_0^{u_2} e^{-a}
 \left[\sqrt{(1-sV)(2a-2ra'+a'^2)}-b\right]dr.                \tag{65.2}
\]
Indeed \(s'=-2r v_2/T,\ a'=r(1-v_2/T)\), and the unit normal condition is \(1=s(T^2+V)+r^2 v_2^2\). From \(dy_2=w(H\,dr-d\nu_2)\), integration by parts gives the integral of \(w(H-\nu_2 a')=w[(1-sV)/T-b]\), which proves (65.2). In particular the two extreme meridians have the same uncorrected action (replace \(V\) by zero); the uncorrected action is strictly larger on every intermediate one.

**Disk-contact test and limitation.** At any first disk departure covered by S64, \(0<b\le.927,\ u_1>1.57\max(.747,b)\); thus \(H-b/2>0\) everywhere. G62 excludes both extreme poles as minima of the angular \(p\). If the minimum were at the middle pole, then \(\beta=p(e_2)\) in (65.2) would satisfy \(a'\le0\) on the entire meridian, since \(a'=r(\beta-p)d_{13}/T\), with \(a'(u_2)=0\). On the fixed middle radial level it would imply \(\beta(r)\ge p(e_2)\) in (65.1). Also in the notation of G62, putting \(n_1=v_1-v_2,\ n_3=v_2-v_3,\ M=m_{13}\) at that pole, the two angular Hessian signs are
\[
 (3n_1-n_3)(-M)\ge n_3 B_1,\qquad
 (3n_3-n_1)(-M)\ge n_1 B_3,\qquad B_i=v_i(1-u_2v_i)(b-2v_i)/u_2^2 .
\]
Here \(B_1>0\): \(v_1>1/u_2\), and if \(v_1\le b/2\) then \(u_2=b+v_1+v_3<2b\), impossible for \(b<1\). The first inequality follows from \(n_3 m_{11}+n_1 M\le0\) and (62.2), the second analogously. Equation (62.1) in both directions and the Hessian signs imply \(M<0\): in particular \(m_{11}-M>0\), which together with the first Hessian sign before substitution suffices. Thus \(n_1>n_3/3\), giving
\(u_2H_2=2+u_2(n_1-n_3)>4/3\).
The mixed support lower bound strengthens this when \(u_2^2\min_\Sigma(wK)>w_2/3\).

The first missing step is a bound on the mixed derivative \(-M\) from **above**, or equivalently a contradiction to these two Hessian inequalities or their meridian consequences. Equations (65.1–2) are global value budgets and do not themselves bound this local fourth-order gauge datum. At an open-face or interior minimum the analogous missing inequality is a strict upper bound on \(H-\operatorname{tr}R\) below \((H-b/2)G/t\) at that point, opposite to the necessary sign of G60. Neither the support budget nor the full signed normal degree integral of T77 gives this pointwise bound directly. No disk-contact exclusion is claimed in these remaining cases.

Internal checks recovered the signed primitive, its positive curvature, the Dirichlet harmonic inequality, the middle-pole action and Hessian signs. This leaves the mixed-derivative bound stated above and does not exclude nonspherical three-dimensional disk contacts.
