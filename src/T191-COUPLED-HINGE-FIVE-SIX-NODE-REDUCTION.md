# T191. A universal five- or six-level obstruction for the coupled hinge

**Result.** In the cubic chamber, a failure of the full T187–188 signed singleton with prescribed support, trace and third moment has a failure on a relaxed counting law with at most **five** off-slot nodes if the distinguished slot \(t\le r_0=.18\), and at most **six** otherwise. Multiplicities in this statement are nonnegative weights. One must still test the reduced laws; no new pressure or profile exclusion is claimed. The reduction is a variational one: it does not presume a common worst spectrum for all derivative directions, or even that the highest curvature must equal the support cap.

## 1. Hypotheses and sharpening

Use the T188 notation with \(g(r)=c_g(r-r_0)_+^3,\ c_g>0,\ \nu>0,\ \dot\nu\ge0\) on \(0\le r\le R_0\), and \(t\) also in the cubic chamber. Prescribe the off-slot moments \(m(1),m(r),m(r^2),m(r^3)\) as in T187. The relaxed class consists of all nonnegative measures m on \([0,R_0]\) with those moments. Repeated nodes in an actual spectrum are thus counted with their multiplicities. The quadratic coefficients are fixed except for the **actual** \(-\nu Q K_i\) contribution with \(Q=m(F),\ F=rg(r)\). In particular use \(H'=H+\nu(Q_*-Q)\) rather than freezing the worst Q before the argument. Assume \(D_*\) and the off-slot \(D_r\) are strictly positive throughout for all these laws. A support bound on Q can verify this separately. The angular factorization is as in (188.2).

With \(0<r_0<R_0\), more precisely:
* For \(t\le r_0\), at most two nodes are needed in \([0,r_0]\) and at most three above it; if there are three above, one is \(R_0\).
* For \(t>r_0\), at most three nodes are needed in \([0,r_0]\), necessarily including zero if there are three; at most three more are needed above. If
\[
       \frac{2(1-t^2)}{1+2t^2}>
       \frac65-\frac25\,\frac{\dot\nu}{\nu}
                    -\frac1{20}\left(\frac{\dot\nu}{\nu}\right)^2,             \tag{191.1}
\]
three above again require \(R_0\).
Thus this variational reduction is particularly short at low t, where the earlier sufficient slotwise K charges are weakest. A law supported only on the lower interval is handled directly by T190 when \(t>r_0\), or by G208 for affine D. If \(R_0\le r_0\), use the same argument with only the low piece, counting the right endpoint once, not twice; the overall five/six bounds persist without the sharper piece counts.

## 2. The self-consistent cubic contact

Suppose a failure. Fix \(X=(w,h)\) witnessing strict failure in T188, minimizing over off-slot laws the dual maximum in (188.2). The compact class and continuous uniformly positive diagonals give a minimizing law, with unique maximizing \(Y=(q,p_{\rm dual})\). Equivalently one may use a fixed X witnessing failure for a law and minimize just over laws with that X. Distinct velocities inside one node are unnecessary by positive D. Let \(v_r\) be the reconstructed stationary velocities and K the resulting \(K_i\), using weighted sums. The stationarity in q enforces the radial constraint. Write \(P(r)=b_r^\top X+j_r^\top Y\); thus \(v_r=-P(r)/D_r\). On the low branch P has degree at most two, and on the high branch it is the same polynomial plus
\(w[\dot\nu g(r)/2-\nu r g'(r)]\).

For any feasible segment through the minimizing law, the derivative of the dual maximum equals minus the integral of
\[
 \phi(r)=\frac{P(r)^2}{D_r}-C_r w^2+\nu K F(r)                              \tag{191.2}
\]
against the law variation. Indeed the explicit two-by-two solve permits differentiation, and its Y derivative vanishes. The changing H' multiplies \(-w^2+v_*^2+3m(v_r^2)=K\), which gives exactly the last term. It must not be omitted. The minimizing law therefore **maximizes** \(m(\phi)\) for its own fixed function (191.2) under the four linear moment constraints.

Consequently a cubic polynomial \(P_3\) majorizes \(\phi\) on the whole interval with equality at the support. To see this, normalize the mass and take the upper boundary of the convex hull of \((r,r^2,r^3,\phi(r))\) over the fixed moment point. At an interior moment point the upper boundary is a finite concave function on a neighborhood, hence has a supporting affine majorant there, and on the entire moment hull by concavity. At a boundary point a nonzero cubic of fixed sign already vanishes on the support, so every law uses at most two nodes. In what follows take an interior point.

## 3. Count the contacts

Write \(Z=D_r(P_3+C_r w^2-\nu K F)-P(r)^2\), a nonnegative function on the slot domain. It is continuously differentiable through onset, so an onset contact is at least a double zero on both branches. Use \(C_r=-6j_0r^3+\nu r^2 g'(r)-\dot\nu r g(r)\) as in T187.

On the low interval, if \(t\le r_0\), D is affine and Z has degree at most four. It cannot have two distinct interior double zeros unless identically zero. Indeed otherwise Z would be a positive multiple of a square of a monic quadratic. For nonconstant D this contradicts \(Z(\alpha)=-P(\alpha)^2\le0\) at the real affine root \(\alpha\) outside the low interval; for constant D the degree-four coefficient is nonpositive. Thus at most two nodes are needed including possible endpoints. If \(t>r_0\), multiply Z by \(t-r>0\); it has degree at most five, hence at most three contacts and if three one is zero (onset counts double when internal to the full interval).

On the high interval \(t>r_0\) makes D quadratic and Z has degree at most six, hence at most three contacts in \((r_0,R_0]\). For \(t\le r_0\), multiply Z instead by \(r-t\). It now has degree at most seven. In either case the coefficient at the stated degree bound is
\[
 (\nu c_g)^2\left[\left(6-2\rho-\rho^2/4\right) w^2-5K\right],
                  \qquad \rho=\dot\nu/\nu .                                   \tag{191.3}
\]
This follows from the leading terms \(5\nu c_g r^2\) of D, \(\nu c_g(\rho/2-3)wr^3\) of P and \(\nu c_g(3-\rho)r^4\) of C. Moreover
\(K\ge 2(1-t^2)w^2/(1+2t^2)\) by Cauchy with weights 1 and 3 on the radial constraint. At a negative witness \(K=w=0\) is impossible (all velocities vanish and the remaining minimizing-coordinate expression is nonnegative). Thus (191.3) is strictly negative whenever (191.1) holds, in particular whenever \(t\le.18\). For degree six this excludes three interior double zeros.

For degree seven there is one more sign. Continue the high polynomial to \(r=t\le r_0\), using \(g_+(r)=c_g(r-r_0)^3\) there. Its value is
\[
 2\nu g_+(t)
 \left[P_3(t)+C_+(t)w^2-\nu K t g_+(t)\right]\le0 .
\]
Indeed \(P_3(t)-6j_0 t^3w^2\ge0\) by the low contact inequality, the high continuation only adds nonnegative terms to C here, and \(g_+(t)\le0\). If the polynomial had three double roots strictly above onset and below \(R_0\), it would be their squared product times a decreasing linear factor nonnegative throughout the high interval. Its value at t would then be positive, a contradiction. Thus at most two interior nodes plus the right endpoint occur above onset. The argument includes \(t=r_0\) with the extra root caused by multiplying the denominator.

## 4. Identically zero branches and exactness

If Z vanishes identically on the affine low branch, its stationary velocity is affine: nonconstant D divides P, and for constant D the identity \(P^2=D(P_3+C_rw^2)\) forces P to be affine. For a quadratic or reciprocal branch, the analogous conclusion holds if the corresponding degree-two denominator is square-free, by divisibility of \(P^2\). Precisely, on a reciprocal low branch \(P^2(t-r)\) is divisible by \((t-r)D_r\), whose value at t is \(2\nu g(t)>0\), so the latter divides P and \(v_r\) is affine. On the quadratic high branch D divides P and again the quotient is affine. A leading term of degree seven strictly negative already rules out an identically zero upper branch when \(t\le r_0\).

A repeated-root denominator on an identically zero branch can be treated directly: if \(D=\gamma(r-\lambda)^2\) or \(D=\gamma(r-\lambda)^2/(t-r)\), the root \(\lambda\) lies outside that closed branch by positivity. P is divisible by \(r-\lambda\); thus \(v_r\) is affine plus a constant times \(1/(r-\lambda)\). In this case preserve one additional resolvent moment on that branch by reweighting by \(1/|r-\lambda|\). The low branch requires original moments through three; apply three-node Radau including the left endpoint to the reweighted measure, exact through degree four. The high branch requires original moments through four to preserve Q; use a three-node Gaussian quadrature on the reweighted measure, exact through degree five. In the affine-velocity case the same node counts suffice, with ordinary two-node Gaussian quadrature on the affine low branch. For completeness, if the reciprocal denominator \((t-r)D_r\) drops to degree one, the identity forces \(\deg P\le1\), divisibility then gives affine velocity. If that denominator is constant, \(\deg P\le1\) still holds and the velocity is at most quadratic; preserve the original low moments through degree four by a three-node Radau rule including zero. This also covers the possible fourth-degree product \(j_r v_r\). The quadratures follow by the orthogonal-polynomial proof in T190, or the analogous one omitting the fixed endpoint. For measures already having fewer positive nodes, keep those nodes as applicable.

Why is the replacement valid without separately preserving \(m(v_r^2)\)? The value of \(P^2/D_r\) on an identically zero branch is the polynomial \(P_3+C_r w^2-\nu K F\) with the **old** K, and therefore its integral is unchanged. The stationarity equations for Y integrate \(j_r v_r\) with \(j_r\) quadratic or lower; the preserved moments and possible resolvent keep these equations unchanged as well. Hence the same Y is still the maximizer and retains the negative value. The replacement on each identically zero branch therefore yields a strict witness with the advertised node bounds. An atom at onset may be assigned to the low side; if replacing only the high side use Gaussian quadrature there (no new atom at its lower endpoint unless the measure was concentrated there). Under (191.1) there is no identically zero high branch at all.

The converse implication is tautological for the relaxed class: failure on a reduced law is failure for a law with the required moments. The result is **not** a claim that nonintegral node weights occur on an optimizer.