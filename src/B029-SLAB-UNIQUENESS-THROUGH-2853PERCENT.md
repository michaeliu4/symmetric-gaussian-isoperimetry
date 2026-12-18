# B029. Exact width-independent slab value and uniqueness through 28.53% smaller-side mass

Combine [S53–54](S053-054-WIDTH-INDEPENDENT-SLAB-INTERVAL.md) with the two independently checked ordinary stationary refinements [R61](R061-RANK-THREE-SUPPORT-DRIFT-0896.md) and [T70](T070-RANK-FOUR-PRESSURE-0870.md). If a dimension-free minimizer with compact convex core has rank three, its positive pressure is \(<.896\); if rank four it is \(<.870\). Indeed its cost at pressure \(\mu\) is at most \(B_2(\mu)\) by the same-mass rank-two competitor; the cited stationary estimates and the previously checked upper strips strictly contradict this for the excluded pressures. For rank at least five the original edge cap from S53 applies.

Write \(A_k(\mu)=\rho_k(r_k(\mu))/(1-F_k(r_k(\mu)))\). Then the largest possible exterior hazard of a nonplanar dimension-free winner is bounded strictly by
\[
 h_c=\max\{A_3(.896),A_4(.870),A_5(2/\sqrt6)\}
     = A_4(.870).
\]
For example, \(1.5781704<A_3(.896)<1.5781706\), \(1.5801019<A_4(.870)<1.5801022\), and \(A_5(2/\sqrt6)<1.557\) by S55. For rank four \(A_4(\mu)=r_4(\mu)^3/(2+r_4(\mu)^2)\). For rank three use \(1-F_3(r)=2\overline\Phi(r)+2r\varphi(r)\). These scalar comparisons follow from the same exponential bounds as the preceding pressure proofs.

Let \(x_c\) be the unique positive solution of \(A_1(x_c)=h_c\). Then
\[
 1.06829<x_c<1.06830,\quad
 v_c=1-F_1(x_c)=2\overline\Phi(x_c)=.2853871185\ldots.
\]
For all \(m\ge 1-v_c\) and \(m<1\), the centered slabs are the unique minimizers up to rotation and Gaussian null sets in every finite ambient dimension. They give the corresponding exact exterior value on the reflected mass interval. A safe explicit bound is \(v=\min(m,1-m)\le .2853\). The disk is strictly worse in this interval: at \(x=1.06<x_c\), the disk hazard \(\sqrt{-2\log(2\overline\Phi(x))}>1.57532\) is above the slab hazard \(A_1(x)<1.57340\), and \(-2\log(2\overline\Phi(x))-A_1(x)^2\) is strictly increasing, since \(A_1'(x)<1\) by the strictly positive Gaussian tail variance. Thus a non-slab winner in this interval cannot have rank one or two.

If the dimension-free value is below the slab branch anywhere on this interval, take the last such mass; it is interior because the hazard of the ordinary Gaussian half-space lower bound diverges near mass one. At that last mass, continuity makes the slab an equal-value competitor. Along the preceding deficit sequence every winner has rank at least three and hence hazard at most \(h_c\), whereas the slab hazard is strictly greater than \(h_c\) at the last mass by openness of a strict deficit. This is impossible. At the endpoint itself no higher rank can tie, since the rank-three/four bounds are strict and the rank-five-or-larger bound is strictly below \(h_c\). By finite attainment and local slab stability the conclusion extends an unquantified amount to the left, exactly as in S54.

This value and equality argument uses the ordinary convex attainment, local stability and pressure estimates, and Milman's plane theorem; it uses neither phase-field width nor Viana/Chen. The planar strip/disk switch at larger mass about .70626 is not reached. The stronger high-hazard rank-three estimates G53/G54 and S56 are separate and do not by themselves close the remaining rank-four sector there.
