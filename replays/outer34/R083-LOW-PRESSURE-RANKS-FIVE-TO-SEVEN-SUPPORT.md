# R083 (Rank R80). Low-pressure long-pole and trace apertures for ranks 5–7

In the convex even-stable smooth compact stationary setting of R71, without any mass restriction, these rows give \(L<L_0,\ 3-Eq<b_0\). The notation, coefficient order and proof are as in [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md) via [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md).

| row | \(n,\ [\mu_-,\mu_+],\ L_0\) | \(y_0,b_0\) | U bracket | \(c,v\) | \(\eta,\lambda\) | \(a_1,a_2,a_3\) | split x |
|---|---|---|---|---|---|---|---:|
|1|5, [.646,.672], 8|.074, 2.581|[1.752,2.365]|1.80,.40|.135,.08|.111,.098,.77|.31|
|2|6, [.632,.657], 9|.078, 2.482|[2.037,2.59]|2,.45|.119,.07|.11,.10,.73|.32|
|3|7, [.620,.646], 9|.083, 2.385|[2.339,2.80]|2.20,.485|.119,.07|.11,.10,.73|.32|

The least coefficients of the quartic, eliminated variance polynomial at the upper endpoint, and the four hinge tests simultaneously at both endpoints exceed respectively
\[
(.0189,.413,.0130,.465,.106,.464),\quad
(.0134,.194,.0269,.593,.283,.442),\quad
(.0088,.057,.0416,.195,.308,.444).
\]
Here \(2U(U-\mu_+)>n-1\) in rows 2–3; in row 1 completing the square as in R75 costs at most \([2-U(U-.672)]_+^2\le .108^2<.012\), within the .413 margin. As usual \(\eta<1/(L_0-\mu_-)\), and \(k/l>1/(1+(L_0-\mu_-)^2)\) for the rolling monotonicity.

At a disk contact as in Stability S71, the lower endpoints apply because \(A_5(.646)<1.44112,\ A_6(.632)<1.441565,\ A_7(.620)<1.44118\), all below \(1.44157\). These inequalities can be checked directly with \(R=(\mu+\sqrt{\mu^2+4n-4})/2\) and \(T_n=1-F_n\), by \(A_n=\rho_n(R)/T_n(R),\ T_{n+2}(R)=T_n(R)+R\rho_n(R)/n,\rho_{n+2}(R)=R^2\rho_n(R)/n\). Use \(T_2=e^{-R^2/2}\) and \(T_1=1-\sqrt{2/\pi}\int_0^R e^{-x^2/2}\,dx\) for the bases (Taylor to degree 100 in x with next-term error, R and the square root normalization bracketed to \(10^{-12}\)). These bounds alone do not exclude disk departures.

Independent exact arithmetic reproduced the three covariance quartics, their variance margins allowing the first-row correction, and all 24 endpoint polar sign tests. The stated trace and support brackets and pressure-floor interfaces were separately checked.
