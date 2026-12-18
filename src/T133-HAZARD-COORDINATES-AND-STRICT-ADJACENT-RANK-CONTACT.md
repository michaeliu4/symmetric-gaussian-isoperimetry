# T133. Hazard coordinates put a positive gap strictly between two adjacent real ranks

**Scope.** Retain exactly the T132 inputs, including G029's smooth compact convex essential winners at off-half masses and B053. This strengthens T132 by moving the comparison from equal mass to equal exterior hazard. It does not exclude the resulting contact. The real rank below is a diagnostic from the exterior normal integral, **not** a profile lower bound involving fractional ranks.

Let \(I=I_\infty,\ J=\inf_j j_j\), and restrict to the mass interval \([1/2,\tau_{78}]\). Set
\[
 h_I(v)=I(v)/(1-v),\qquad h_J(v)=J(v)/(1-v).
\]
These have the same endpoints and are strictly increasing and bi-Lipschitz. In fact both perimeters are at least .549, their a.e. positive pressures b are at most .38, and \(h_I'=(h_I-b)/(1-v)\), similarly for J; use T129 and the monotone arc pressures for J. Write \(v=v(h),\ w=w(h)\) for the two inverses respectively. Thus \(v\ge w\), and
\[
              g(h)=\log\frac{1-w(h)}{1-v(h)}\ge0 .
\]
Its endpoints are zero, and any strict profile deficit gives a positive maximum.

**Conclusion.** Every positive maximum occurs at \(w=\tau_{k,k+1}\) for some \(k\ge8\). At such a maximum \(v>w\); set \(P=I(v)\). For **every** actual winner at v, with essential rank n, pressure \(H-u=-b\) (H is the sum of the outward curvatures), and mean support U, one has
\[
 \begin{gathered}
 b_{k+1}(w)< b < b_k(w),\qquad
 J(w)-P=h(v-w),\\
 R_k(w)<R<U,\qquad
 k<r:=1+R(R-b)<k+1,\qquad k+1\le n\le4/b^2-1,                       \tag{133.1}\\
 D(1/R,b)=1/h,
 \end{gathered}
\]
where D is T131's exterior integral. In fact R is strictly between \(R_k(w)\) and \(R_{k+1}(w)\). The T131 **two-node secant** applies without any pressure extension or loss, even though the two masses differ.

## 1. The exterior diagnostic

Use \(b=-I'_+(v)\) for the right-continuous pressure curve; at a corner also allow any intermediate value between the left and right limits. It is nondecreasing, with \(3(v-1/2)\le b\le.38\) on the open interval, by T129. For each such point and b the equation \(D(x,b)=1/h\) has a unique solution \(0<x<1/b\), with \(R=1/x\). Indeed \(D_x>0\) and \(D_b<0\) from T131–132. At every differentiability volume the exterior Jensen inequality gives
\[
 D(1/U,b)\le1/h,\qquad 1/U\ge b/2,
\]
the second inequality by R27. Passing to the left limit and using monotonicity in b proves \(D(0,b)<1/h\) even along the whole vertical pressure jump (strict at the left limit since \(b>0\)). At the other endpoint
\[
 D(1/b,b)=\int_0^\infty e^{-t^2/2-bt}\,dt
 \ \ge\ \sqrt{\pi/2}\,(1+.38^2/2)-.38-.38^3/3
 >.94>.5/.549\ge 1/h
\]
by monotonicity and the cubic Taylor lower bound. Thus x and r are smooth functions of \(h,b\) near each interior point of this completed pressure graph.

For an actual winner at any such volume v its pressure lies between the one-sided pressures by first variation. T132 gives \(U\ge R\), and
\[
                  U^2\le n-1+bU,\qquad n\le4/b^2-1 .
\]
Thus \(r\le n\). Whenever \(I(v)<J(v)\), the exterior inequality is strict: ordinary stability gives \(Eq\le 1-b/U-2\operatorname{Var}(u/U)\), \(q=|A|^2\), and constant support on the smooth compact convex chamber would force a centered ball. Nonconstant support gives strictness in the rational curvature bound inside the exterior integral. Therefore \(U>R\) and \(r<n\) in this case.

## 2. Monotone real rank

At a.e. v the profile is twice differentiable, and the upper support from dilation gives
\[
 b'\ \ge\ \frac{2-b/U+2\operatorname{Var}(u/U)}{I(v)}
     \ \ge\ \frac{2-bx}{I(v)}.                                        \tag{133.2}
\]
For the same x and b the exterior integral obeys
\[
                  -x^2D_x+(2-bx)D_b=-1+bD.                           \tag{133.3}
\]
Indeed fix the real number \(d=R(R-b)>0\) and vary R, so \(dx/dR=-x^2,\ db/dR=2-bx\). In that variation D is exactly \((1-F_{d+1}(R))/\rho_{d+1}(R)\) by (131.1); its R derivative is the right side. The actual exterior ratio \((1-v)/I(v)\) has derivative \((-1+bD)/I(v)\) a.e. Consequently
\[
 x'+x^2/I=(-D_b/D_x)\,e,\qquad
 -r'=\left[R+(2R-b)R^2(-D_b/D_x)\right]e,\qquad
 e=b'-(2-bx)/I\ge0 .                                                  \tag{133.4}
\]
Both equalities are in the mass variable. In particular \(r'\le0\) and \(r'<0\) almost everywhere on the open deficit set, since every such winner is nonround.

For completeness, the singular part also has the required sign. On every compact interior mass interval one may parametrize the completed graph of the monotone b by \(t=v+b\), linearly filling each vertical jump in b at fixed v. Then v and b are nondecreasing 1-Lipschitz functions of t. Compose with \(h_I(v)\) and the smooth diagnostics above (now with compact graph). At a.e. parameter where \(dv/dt>0\), the a.e. mass calculation (133.4) applies by the monotone change-of-variables formula. Where \(dv/dt=0\) the hazard derivative vanishes and \(dx/dt=(-D_b/D_x)\,db/dt\ge0\), so \(dr/dt\le0\) again. This proves that r is nonincreasing along the completed graph; no absolute continuity of the pressure as a function of mass is assumed.

## 3. Sign of the hazard displacement

On an open candidate arc of rank j, a.e.
\[
                g'(h)=\frac1{h-b}-\frac1{h-b_j(w)}.                   \tag{133.5}
\]
For fixed h the diagnostic r is strictly decreasing in b, because \(x_b=-D_b/D_x>0\) and \(r=1+R(R-b)\), \(R>b\). At \(b=b_j(w)\), the equation has \(R=R_j(w)\), \(r=j\). Therefore the sign of (133.5) is the sign of \(j-r\). On that arc the sign can only change from negative to positive, by §2. Thus a positive maximum cannot lie inside: any such interior maximum would force a neighboring interval of positive constant g, hence \(r=j\) almost everywhere there, contradicting strict decrease on deficit intervals. This uses only the Lipschitz continuity of g.

At a positive maximizing knot \(w=\tau_{k,k+1}\), the adjacent arcs have ranks \(k+1\) on the left and k on the right. If any value of r on the vertical pressure segment were at least \(k+1\), then everywhere immediately to its left \(r\ge k+1\), so g is nonincreasing there and hence must be constant there at the positive maximum. This was just excluded. Likewise \(r\le k\) at any point of the segment would force a positive constant interval to the right. Hence \(k<r<k+1\) throughout the pressure segment. The b and R bounds in (133.1) follow by strict monotonicity at fixed h and comparison with the two exact nodes. This proves the conclusion.

## 4. Interface with the signed normal tilt

At these paired masses take C and \(\gamma\) from the **knot** construction of T131 at this b. It uses only the adjacent pressure bracket at w. The neighboring pressure-sphere masses satisfy \(m_k<w<m_{k+1}\). Moreover
\[
              \gamma<\frac{j_k(m_k)}{1-m_k}<h.
\]
The first inequality is the positivity of \(C-\gamma/2=j_k(m_k)-\gamma(1-m_k)\). For the second, the χ hazard is strictly increasing in radius: its reciprocal is the integral of \(\rho_j(R+t)/\rho_j(R)\) over \(t\ge0\), decreasing by strict log concavity. Thus
\[
 C-\gamma(v-\tfrac12)\ \ge\ J(w)-\gamma(v-w)
 =I(v)+(h-\gamma)(v-w)>I(v).
\]
In particular it still suffices to show the same signed paired-tube upper bound \(EY\le1\) as in T131, now only at these strict nested-rank contacts. This last estimate in the full pressure aperture remains open.
**Internal check.** The coordinator verified existence and uniqueness of the exterior diagnostic on the entire completed pressure graph, the sphere derivative identity, the signs on the singular part, the exclusion of a constant positive smooth-arc gap, and the strict secant budget at the paired knot. This is the dimension-free remaining-gap reduction; it is not a lower bound by a continuous-rank envelope or a fixed-ambient proof.
