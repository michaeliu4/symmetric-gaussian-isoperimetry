# V192. Inverse norm by a second chord, one rank up

Use V190 definitions and the following hypotheses:
\[
 .052\le\epsilon\le.0592,\quad 1.02\le B\le1.112,\quad b>.25083,
 \quad p\ge .28,\quad E(1/p-1)^2\le .0105,\quad E(p-1)^2\le.86\epsilon^2,
\]
\[
 M\succeq .495(I+2N),\qquad N\preceq .225I,\quad N\preceq .73aM,\qquad \Sigma\preceq1.017I.
\]
Keep the same fourth and eighth moment hypotheses as in V190. These imply
\[
 \|K\|<2.56,\qquad\|K-1.285 I\|<1.274,\qquad
 \|K^{-1}\|<2.33,\qquad \|K^{-1}-1.301 I\|\le1.301.
\]
No rank conclusion is included here.

First \(\Sigma\succeq I-(1-b/.73)N\succ.852 I\). With \(M\) symmetric, \(N\succeq\epsilon M\Sigma^{-1}M\) by covariance. In a largest eigenvector of M with eigenvalue m, writing \(N_0\) for N in that direction, we get
\[
 m^2\le N_0(1-N_0)/\epsilon+BN_0m\le .225(.775)/.052+1.112(.225)m,
\]
so \(m<1.961\). Also \(\|M\Sigma^{-1}\|\le\sqrt{.225/(.052\cdot.852)}\). For arbitrary unit e write \(x=\sqrt{N_{ee}/\epsilon}<2.081\). Then
\[
 \|e^\top \Delta\|\le .0592\sqrt{.86}\left[3(3.08+(1+1/.28)\sqrt{112\cdot .0105})\right]^{1/4}x <.1217 x
\]
as in V190. Adding \(.1217(2.081)/.852\) to the \(M\Sigma^{-1}\) bound gives the stated norm of K. For the centered version, \(\|M-1.285\Sigma\|\) is at most
\[
 \max\{1.961-1.285(.775+.052\cdot1.02\cdot1.961),\quad
 1.285-(1-.06584\cdot1.285).495\}<.8319.
\]
This gives the centered bound on dividing the total by .852.

For the inverse write \(m=e^\top M e\ge .495+.05148x^2\).
Since \(\Sigma^2\preceq1.869\Sigma-.852(1.017)I\),
\[
 \|\Sigma e\|\le(1+\|\Sigma e\|^2)/2\le
 \{1+1.869(1-.052x^2+.06584m)-.852(1.017)\}/2
 <2.33(m-.1217x)\le2.33\|K\Sigma e\|.
\]
For the strict sign substitute the lower bound on m; the right side minus the left then has minimum \(>.0000835\) by completing a square.

For the centered inverse repeat V190 §2 with \(Q=M-.495 I,\ v=e^\top Qe\ge.05148x^2\). Thus
\[
 e^\top K e\ge .983(.495+v-.1217x)+(.495-.13387x)t-\sqrt{.191\cdot1.466\,vt}
 > 1/2.602.
\]
Indeed completing in \(\sqrt t\) leaves a coefficient at v of at least \(.983-.191(1.466)/(4(.495-.13387x))>0\).
Substitute the lower bound on v and multiply by \(.495-.13387x>0\); then
\[
 P=(.495-.13387x)[.983(.495+.05148x^2-.1217x)-1/2.602]
       -.191(1.466)(.05148)x^2/4
\]
has cubic Bernstein coefficients on \([0,2.081]\) above
\(.05062,.0000476,.003549,.0000756\) respectively, by endpoint values and derivatives. The accretivity inequality gives the last conclusion as in V190.
