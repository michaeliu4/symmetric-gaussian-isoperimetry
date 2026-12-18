## T121. Transporting the exterior volume budget into the inward width: rank at least 75

Let a smooth compact convex centrally symmetric chamber in rank \(r\ge3\) have \(H=u-b\), \(b>0\), mass \(m\), perimeter \(P\), normalized boundary law \(E\), and \(q=\sum\kappa_i^2\). Put
\[
 F(v)=\int_0^\infty e^{-bt-(1+v)t^2/2}\,dt .
\]
Suppose \(P\le P_0\) and choose \(v_0>0\) with \(F(v_0)\ge(1-m)/P_0\). Suppose also
\[
 2b^2<\frac{F''(v_0)}{-F'(v_0)},\qquad
 2b^2<\frac{-F'(v_0)}{F(v_0)}.                                \tag{121.1}
\]
Then the signed-distance sweepout has maximal perimeter at most
\[
 P_0\exp\{b^2/(2(1+v_0))\}.                                    \tag{121.2}
\]
No separate bound on a curvature maximum or even on a curvature moment is required.

**Proof.** The exterior nearest-foot formula and \((1+x)e^{-x}\ge e^{-x^2/2}\) for \(x\ge0\) give \(P E F(q)\le1-m\). For \(0<z\le 2b^2\), put
\[
 \lambda=\frac{e^{-zv_0}}{-F'(v_0)},\qquad
 W(v)=\frac{1-e^{-zv}}{z}+\lambda F(v).
\]
The function \(e^{-zv}/(-F'(v))\) is strictly log-concave since \(-F'\) is a nondegenerate Laplace transform. It is increasing at \(v_0\) by (121.1), and tends to zero at infinity by scaling \(t\mapsto t/\sqrt{1+v}\). Its value at \(v_0\) is \(\lambda\). Thus \(W'\) has signs negative, positive, negative, with the first transition at \(v_0\); the only other possible global minimum is at infinity. But \(W(\infty)-W(v_0)=e^{-zv_0}/z-\lambda F(v_0)>0\) by (121.1). Averaging yields
\[
 P E e^{-zq}\le P(e^{-zv_0}-z\lambda F(v_0))+z\lambda(1-m)
 \le P_0 e^{-zv_0},
\]
using exactly the same strict sign in the last step.

On inward distance \(0<t\le 2b\) the principal factors at a nearest foot satisfy \((1-t\kappa_i)_+ e^{t\kappa_i}\le e^{-t^2\kappa_i^2/2}\) by convexity. Discarding the cut restriction gives the perimeter upper bound
\(e^{bt-t^2/2}P E e^{-qt^2/2}\), at most (121.2) by the last display. Other signed distances need only the bound \(P\), as in B048. The sweep and width input are exactly T35–36/B048; the cut estimate is needed only at regular levels, with the same continuous recovery or lower semicontinuity as there.

**Finite half.** Set \(m=1/2,\ P_0=c=1/\sqrt\pi\), use \(b<.065\) by T120, and take \(v_0=.854,\ a=1+v_0\). Taylor's lower bound for \(e^{-.065t}\) through degree three gives
\[
 F(v_0)\ge\sqrt{\frac{\pi}{2a}}\left(1+\frac{.065^2}{2a}\right)
        -\frac{.065}{a}-\frac{.065^3}{3a^2}>.88642>\sqrt\pi/2.
\]
Also \(F(v_0)<1,\ .22<-F'(v_0)<.25,\ F''(v_0)>.18\) by integrating \(1-.065 t\le e^{-bt}\le1\) against \(t^j e^{-at^2/2}\), \(j=0,2,4\). Thus (121.1) holds. The modal density \(p_r=\rho_r(\sqrt{r-1})\) is a lower bound for this width and strictly decreases with rank; at rank 74,
\[
 \frac{p_{74}^2}{c^2}\,\exp(-.065^2/1.854)
 = \frac{\pi\,73^{73}}{2^{72}(36!)^2} \exp(-73-.065^2/1.854)
 >1.000003 .
\]
For example take \(\pi>3.14159\), bound \(e^y\) by its degree-14 sum plus \(y^{15}/(15!(1-y/16))\) at \(y=(73+.065^2/1.854)/128\), then raise to the 128th power. Thus any finite dimension-free half winner has essential rank at least 75. The actual useful bound is \(1.854\cdot 2\log(p_r/c)\le b^2\); the effective rank conclusion concerns no other stationary chambers. This does not exclude all remaining finite ranks.

**Internal review.** Stability and the coordinator checked the exterior and inward normal-map inequalities, the global tangent comparison, the strict positive coefficient of P, and the exact finite-rank modal comparison. See the [directed arithmetic replay](T121-two-sided-width-check.py). This concerns the dimension-free half winner, not arbitrary ambient half minimizers.
