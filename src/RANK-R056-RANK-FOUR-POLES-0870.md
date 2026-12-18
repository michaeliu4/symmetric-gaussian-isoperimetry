# R56. Two-pole estimate for compact rank four at pressure .870

Keep the hypotheses of R53, now with \(.870\le\mu\le.884\). Then
\[
 1.52<u\le r<3.55,\qquad 2.166<U<2.23,\quad P<.500,\quad
 s=EG+V<.193,\quad E(u-2.05)^2<.053.
\]
This strengthens the support range only; a new cost estimate is needed to lower R53's pressure threshold.

In R53's quartic substitute .870 for .884, obtaining coefficients at \(y=.2179-z\) above \(.00014,4.47,25.89,108.54,298.24\). Hence \(y>.2179\) and \(b<2.4099\). As in R53 we obtain
\[
 U\ge6(.87)/2.4099>2.166,\quad U\le R_4(.884)<2.23,\quad
 P\le8e^{-2}/U<.500,\qquad s\le3-wU^2<.193,\quad w=1-2.4099/6.
\]
Also
\[
 V\le \min\left\{(.4099U^2-.87U)/2,\; \frac{U^2}{6+U^2}(3w-w^2 U^2)\right\}.
\]
Indeed for the second bound combine \(Eq\ge(V+(U-\mu)^2)/3\) with the centered dilation inequality \(2V\le(1-Eq)U^2-\mu U\), then maximize \(3-3\mu/U-(U-\mu)^2\) to \(\mu=(1-w)U\), valid since \(2wU>3/U\). Add \((U-2.05)^2\) on both branches. The first expression increases to \(U=2.194\), while the second decreases thereafter: its derivative is at most \(.24\cdot.076-.44\cdot2w^2\cdot2.194+.36<0\). At the split the two values are below .05291 and .05264 respectively.

For the short pole, an inradius at most 1.52 would force \(T_e/U\ge g(1.52)J_0(3+.87 U)\), in R53's rank-four notation. Since \(g(1.52)>.43835\), the lower bound exceeds .2960 at \(U=2.166\) and .2981 at \(U=2.20\). But \(T_e/U\le1-3(.87)(1+2\cdot.2179)/(2.4099 U)<.2932\) through \(U=2.20\), and thereafter \(M_e\le.3463\) gives the coordinate Cauchy bound below .29673, as in R53.

For the long pole suppose \(L\ge3.55\), and apply Rank R55's truncated test; \(1/(3.55-.870)>.373\). In (47.2) take
\[
 (l,k)=(3.177,1.677),\quad r_0=\mu/2.4099,\quad \lambda=.386,\quad
 Q(y)=q_*(\min(y,2.64^2)),\quad
 q_*(y)=.3388-.040875y+.0048085y^2-.0002086y^3
\]
with variance budget .053 instead of .067. On \([0,2.64^2]\) the cubic Bernstein coefficients of \(q_*\) exceed .216 and those of \(q_*+2y q_*'\) exceed .053. Here are the lower bounds on the least coefficients, as in Rank R55:

| polynomial | degree | interval and basis | \(\mu=.870\) | \(\mu=.884\) |
|---|---:|---|---:|---:|
|\(D_0\)|14|[0,.89], Bernstein|.0074|.032|
|\(S\)|7|[.89,2.64], Bernstein|.096|.088|
|\(D_1\)|14|[.89,1.3], Bernstein|.018|.153|
|\(D_1\)|14|[1.3,1.8], Bernstein|.051|.184|
|\(D_1\)|14|[1.8,2.2], Bernstein|.021|.148|
|\(D_1\)|14|[2.2,2.64], Bernstein|.026|.152|
|\(S\)|1|[2.64,∞), powers of \(s-2.64\)|1.18|1.19|
|\(D_1\)|2|[2.64,∞), powers of \(s-2.64\)|.038|.161|

This proves the claim as before.

Additionally,
\[
 t=r^2\le 3.55^2-2\log[(3.55-\mu)/(u-\mu)].
\]
Indeed the derivative of \(t-2\log(u-\mu)\) along \(X=x^\top\) is \(2G-2A(X,X)/H\ge0\) by convexity. Along that flow \(t\) increases with derivative \(2G\) and is bounded; a subsequence therefore approaches \(G=0\), where \(t=u^2\). The convex function \(u^2-2\log(u-\mu)\) has its larger endpoint value on \([1.52,3.55]\) at 3.55. This proves the additional bound, also implying \(t\le3.55^2-2(3.55-u)/(3.55-\mu)\).


Internal audit: an independent rational expansion reproduced the quartic and sixteen pole table entries, the moment and short-pole comparisons and the flow inequality. This is a support packet alone, not yet the corresponding cost exclusion.
