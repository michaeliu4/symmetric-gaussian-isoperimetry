# B149. No vanishing-defect sequence of actual positive contacts through .22

**Claim (qualitative, not an exclusion).** For actual positive maximizing T133 contacts with \(.20\le b\le.22\), there is an \(\epsilon_*>0\), independent of the contact, such that \(L_0=\Lambda/b^2>\epsilon_*\) and \(T>\epsilon_*/1.183\). This proof is geometric and gives no practical numerical size of \(\epsilon_*\). It does not close any pressure or prescribed dimension.

Use the established essential rank \(2\le n\le69\) (S98zzd), \(a\ge b/2\ge.10\), the R165 floor \(M=EA\succeq .480b I\), and \(M^2\preceq S=E\nu\nu^\top\) from the boundary covariance (as in S98zzd). Also \(\operatorname{Var}p\le\Lambda/2\), \(p=au\), \(u=x\cdot\nu\), and \(\Lambda<1\). At a farthest point \(R e\), central symmetry and the two support points \(\pm Re\) give \(u\ge R|e\cdot\nu|\) everywhere. Hence
\[
 (.096)^2\le e^\top S e \le E u^2/R^2,\qquad
 E u^2=(1+\operatorname{Var}p)/a^2\le150 .
\]
All actual cores therefore have a common finite outer radius. They have a common positive inradius because \(H=u-b\ge0\) on their smooth convex boundaries: every supporting normal occurs, so the support function is at least \(b\ge.20\). This diameter argument needs all essential axes, not a blind extension after arbitrary padding.

Suppose \(L_0\downarrow0\) along positive maximizing contacts. Pass to one fixed n (bounded above by 69) and a subsequence with \(a\to a_0>0,\ b\to b_0\) in the given ranges. Convex compactness with the common inner/outer balls gives Hausdorff convergence. In radial graph coordinates their radii and first derivatives are uniformly bounded by those balls: with polar direction \(\theta\), \(\nu\cdot\theta=u/|x|\) is bounded away from zero. The principal curvatures are bounded by \(H=u-b\) because the surfaces are convex. The radial graphs thus have uniformly bounded second derivatives; the prescribed smooth equation \(H=x\cdot\nu-b\), in a uniformly elliptic radial graph chart, bootstraps this to uniform local \(C^{2,\alpha}\) bounds and smooth subsequential convergence. For example use the quasilinear elliptic Schauder estimate on finitely many fixed charts after the \(C^{1,1}\) bound; then differentiate the equation to bootstrap. This is smoothness on the essential spheres, not a regularity assertion for arbitrary minimizers. Gaussian perimeter means converge.

By even stability, \(\operatorname{Var}p\le b^2 L_0/2\to0\). Since \(Ep=1\), the limit support is constantly \(u=1/a_0\) at every point of its smooth boundary. Its normal map hits all directions since the limit is compact and convex; hence every support function value is \(1/a_0\), and the limit is exactly the centered ball.

The centered ball of radius \(R=R_n(b_0)\) satisfies \(R-(n-1)/R=b_0\). It is locally isolated among centrally symmetric stationary hypersurfaces when pressure is the parameter. Indeed the derivative of \(H-x\cdot\nu+b\) for normal graphs at the sphere is \(-\Delta_{\partial B_R}-(n-1)/R^2-1\). Its constant mode is negative, the degree-two eigenvalue is \((n+1)/R^2-1>0\), and all higher even modes are larger. The strict sign follows from \(b_0\sqrt{n+1}\le.22\sqrt{70}<2\), which gives \(R<\sqrt{n+1}\). Odd translations are not in the symmetric graph space. The elliptic implicit function theorem on even Hölder graphs therefore gives a unique nearby stationary graph for each b near \(b_0\), namely the known centered ball of radius \(R_n(b)\). The convergent sequence eventually consists of centered balls. Such a ball cannot have perimeter strictly below the dimension-free cylinder envelope at its own mass, contrary to a positive T133 contact. This proves the positive L threshold.

Finally \(L_0\le T/(1-.22\cdot.70)<1.183T\) by S98zzf's universal \(Z\preceq.70M\) and the exact exterior matrix price. This transfers the threshold to T. The argument is **not quantitative** and cannot be used to discard a specified small-T box in an explicit comparison.


Independent cold pass: Rank verified the uniform diameter, smooth compactness and parameter isolation. This remains qualitative.
