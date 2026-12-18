# Rank R58. Rank-four support and moments through pressure .848

Assume R53's compact convex rank-four hypotheses and \(.848\le\mu\le.870\). Then
\[
 1.40<u\le r<4.10,\qquad 2.091<U<2.221 .
\]
For \(.860\le\mu\le.870\) we also have
\[
 U>2.1329,\quad V<.05245,\quad P<.508,\qquad
 .018 EG+.08 E(u-2.15)^2<.00741 .
 \tag{58.1}
\]
Only the latter range has an unconditional cost budget here.

**Uniform bounds.** In R53's quartic substitute .848, obtaining ascending coefficients at \(y=.1899-z\) above \(.00039,5.84,39.68,154.35,308.24\). Thus \(m_1>.1899,\ b<2.433,\ U\ge .848\cdot6/2.433>2.091,\ U\le R_4(.87)<2.221\). We have, as in R56,
\[
 V\le V_1=(.433U^2-.848 U)/2,\qquad
 V\le V_2=(3w-w^2U^2)U^2/(6+U^2),\quad w=.5945 .
\]
Hence \(E(u-2)^2<.10\): add \((U-2)^2\) on both branches and split at \(U=2.129\), with the first branch increasing before the split and the second decreasing afterwards (derivative at most \(.24\cdot.182-.43\cdot2w^2\cdot2.129+.442<0\)). At the split both values are below .096.

If the inradius is at most 1.40, a shortest axis has \(T_e/U\ge g(1.40)J_0(3+.848U)\) in R53's notation, where \(g(1.40)>.49999\). This lower bound exceeds \(.3287,.3320,.3333\) at \(2.091,2.14,2.159\), respectively. However \(T_e/U<1-1.44275/U\) by the three transverse contributions, subtracting \(3(.848)(1+2\cdot.1899)/2.433>1.44275\) from \(U\). This gives \(T_e/U<.3259\) through \(U=2.14\) and \(<.3318\) through \(U=2.159\); thereafter coordinate Cauchy with \(M_e<.4303,\ \mu/U\le.4055\) gives \(T_e/U<.3327\). This proves the lower pole bound.

Initially \(L\le\sqrt{5/.1899}<5.2\). If \(L\ge4.10\), use \(1/(4.10-.848)>.307\) in R47. In (47.2) take \(r_0=\mu/2.433,\ (l,k)=(3.793,1.693),\ \lambda=.225,\ Q(y)=.321-.04165y+.00505y^2\), with cost budget .10. Both \(Q,Q_1\) are positive by discriminants. The following lower bounds on the least coefficients give the contradiction:

| polynomial | degree | interval and basis | \(\mu=.848\) | \(\mu=.870\) |
|---|---:|---|---:|---:|
|\(D_0\)|10|[0,.75], Bernstein|.016|.058|
|\(S\)|5|[.75,5.2], Bernstein|.087|.075|
|\(D_1\)|10|[.75,1.47], Bernstein|.069|.246|
|\(D_1\)|10|[1.47,2.3], Bernstein|.028|.190|
|\(D_1\)|10|\(s\ge2.3\), powers of \(s-2.3\)|.00049|.00049|

**Upper-pressure refinement.** For \(\mu\ge .860\), R53's quartic at \(y=.2048-z\) with .860 replacing .884 has ascending coefficients above \(.00031,5.01,31.67,129.42,302.69\). Therefore \(m_1>.2048,\ b<2.4192,\ U>2.1329\), and \(P\le8e^{-2}/U<.508\). Now replace \(.433,.848,w\) in \(V_1,V_2\) by \(.4192,.860,.5968\). The first bound increases and the second decreases, and both are below .05245 at 2.167. Finally
\[
 .018 EG+.08 E(u-2.15)^2\le
 .018(3-.5968 U^2)+.031(.4192 U^2-.86 U)+.08(U-2.15)^2.
\]
The right side is convex in \(U\) and is below .00741 at both 2.1329 and 2.221. This proves (58.1).


Independent check of the ten Bernstein rows and the pole transfer passed. This gives support and moments, not a cost comparison independently of T71.
